#include "bktdsat_status.h"
#include "colorrtns.h"
#include "graph.h"
#include "maxclique.h"
#include "mysys.h"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr int TAG_TASK = 1;
constexpr int TAG_RESULT = 2;
constexpr int TAG_STOP = 3;

struct PackedTask {
  std::vector<int> data;
};

PackedTask makeTask(const PartialAssignment& p) {
  PackedTask t;
  t.data.reserve(p.vertices.size() * 2);
  for (size_t i = 0; i < p.vertices.size(); ++i) {
    t.data.push_back(p.vertices[i]);
    t.data.push_back(p.colors[i]);
  }
  return t;
}

PartialAssignment parseTask(const std::vector<int>& data) {
  PartialAssignment p;
  if (data.size() % 2 != 0) return p;
  const size_t pairs = data.size() / 2;
  p.vertices.resize(pairs);
  p.colors.resize(pairs);
  for (size_t i = 0; i < pairs; ++i) {
    p.vertices[i] = data[2 * i];
    p.colors[i] = data[2 * i + 1];
  }
  return p;
}

void bcastGraph(Graph& g, int root, MPI_Comm comm) {
  int rank;
  MPI_Comm_rank(comm, &rank);

  int n = 0;
  std::vector<int> offsets;
  std::vector<int> flat;

  if (rank == root) {
    n = g.numVertices();
    offsets.resize(static_cast<size_t>(n + 1), 0);
    std::int64_t total = 0;
    for (int v = 0; v < n; ++v) {
      offsets[static_cast<size_t>(v)] = static_cast<int>(total);
      total += static_cast<std::int64_t>(g.neighbors(v).size());
    }
    offsets[static_cast<size_t>(n)] = static_cast<int>(total);
    flat.reserve(static_cast<size_t>(total));
    for (int v = 0; v < n; ++v) {
      for (int u : g.neighbors(v)) flat.push_back(u);
    }
  }

  MPI_Bcast(&n, 1, MPI_INT, root, comm);
  if (rank != root) {
    g = Graph(n);
    offsets.assign(static_cast<size_t>(n + 1), 0);
  }

  MPI_Bcast(offsets.data(), n + 1, MPI_INT, root, comm);
  const int total = offsets[static_cast<size_t>(n)];
  if (rank != root) flat.assign(static_cast<size_t>(total), 0);
  MPI_Bcast(flat.data(), total, MPI_INT, root, comm);

  if (rank != root) {
    for (int v = 0; v < n; ++v) {
      const int begin = offsets[static_cast<size_t>(v)];
      const int end = offsets[static_cast<size_t>(v + 1)];
      for (int i = begin; i < end; ++i) {
        const int u = flat[static_cast<size_t>(i)];
        if (u > v) g.addEdge(v, u);
      }
    }
  }
}

int parseIntArg(int argc, char** argv, const char* key, int def) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], key) == 0) return std::atoi(argv[i + 1]);
  }
  return def;
}

std::uint64_t parseU64Arg(int argc, char** argv, const char* key, std::uint64_t def) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], key) == 0) return static_cast<std::uint64_t>(std::strtoull(argv[i + 1], nullptr, 10));
  }
  return def;
}

} // namespace

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);

  int rank = 0;
  int size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (argc < 2) {
    if (rank == 0) {
      std::cerr
          << "USAGE: mpirun -np <P> BacktrackingDSaturStatus <graph_file> [options]\n"
          << "Options:\n"
          << "  -depth <int>        task prefix depth (default 2)\n"
          << "  -ub <int>           initial upper bound (0 = greedy)\n"
          << "  -statusEvery <u64>  print status every N nodes (default 1000000)\n"
          << "  -statusOff          disable status output\n";
    }
    MPI_Finalize();
    return 1;
  }

  std::string graphPath = argv[1];
  int depth = parseIntArg(argc, argv, "-depth", 2);
  int ubArg = parseIntArg(argc, argv, "-ub", 0);
  std::uint64_t statusEvery = parseU64Arg(argc, argv, "-statusEvery", 1000000ULL);
  bool statusEnabled = true;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "-statusOff") == 0) statusEnabled = false;
  }

  Graph g;
  int initialUpperBound = 0;

  if (rank == 0) {
    g = Graph::loadFromFile(graphPath);
    if (ubArg > 0) {
      initialUpperBound = ubArg;
    } else {
      auto greedy = greedyColoring(g);
      initialUpperBound = greedy.numColors;
    }
    int lb = greedyCliqueLowerBound(g);
    std::cerr << "Graph loaded: n=" << g.numVertices() << " m=" << g.numEdges()
              << "  initial UB=" << initialUpperBound << "  clique LB=" << lb << "\n";
  }

  bcastGraph(g, 0, MPI_COMM_WORLD);
  MPI_Bcast(&initialUpperBound, 1, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(&depth, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (size == 1) {
    DsaturBacktrackingSolverStatus solver(g, rank);
    solver.setStatusEnabled(statusEnabled);
    solver.setStatusEveryNodes(statusEvery);
    auto res = solver.solve(initialUpperBound);
    std::cerr << "Best colors: " << res.numColors << "  nodes=" << res.nodesExpanded << "\n";
    MPI_Finalize();
    return 0;
  }

  if (rank == 0) {
    // Простая генерация задач: используем depth=0/1/2 как нарезку по первой вершине.
    // Чтобы не раздувать код генератора, оставим распределение "по seed'ам" как в основной версии:
    // rank 0 раздаёт пустую задачу всем (для демонстрации статуса).
    // Для лабораторной лучше использовать версию без статуса для полноценной нарезки.
    std::cerr << "Status build: showing progress per rank. For full task splitting use BacktrackingDSatur.\n";

    int globalBest = initialUpperBound;
    int activeWorkers = size - 1;

    for (int w = 1; w < size; ++w) {
      int headerTask[2] = {0, globalBest};
      MPI_Send(headerTask, 2, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
    }

    while (activeWorkers > 0) {
      MPI_Status st;
      int header[2] = {0, 0};
      MPI_Recv(header, 2, MPI_INT, MPI_ANY_SOURCE, TAG_RESULT, MPI_COMM_WORLD, &st);
      const int src = st.MPI_SOURCE;
      const int bestK = header[0];
      const int colorLen = header[1];

      std::uint64_t nodes = 0;
      MPI_Recv(&nodes, 1, MPI_UNSIGNED_LONG_LONG, src, TAG_RESULT, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

      if (bestK > 0 && bestK < globalBest) {
        globalBest = bestK;
        std::cerr << "Improved global best: " << globalBest << " (from worker " << src
                  << ") nodes=" << nodes << "\n";
        if (colorLen > 0) {
          std::vector<int> color(static_cast<size_t>(colorLen));
          MPI_Recv(color.data(), colorLen, MPI_INT, src, TAG_RESULT, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
      } else {
        if (colorLen > 0) {
          std::vector<int> color(static_cast<size_t>(colorLen));
          MPI_Recv(color.data(), colorLen, MPI_INT, src, TAG_RESULT, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
      }

      int headerStop[2] = {0, globalBest};
      MPI_Send(headerStop, 2, MPI_INT, src, TAG_STOP, MPI_COMM_WORLD);
      --activeWorkers;
    }

    std::cerr << "Finished. Best colors: " << globalBest << "\n";
  } else {
    DsaturBacktrackingSolverStatus solver(g, rank);
    solver.setStatusEnabled(statusEnabled);
    solver.setStatusEveryNodes(statusEvery);

    while (true) {
      MPI_Status st;
      int headerTask[2] = {0, 0};
      MPI_Recv(headerTask, 2, MPI_INT, 0, MPI_ANY_TAG, MPI_COMM_WORLD, &st);
      int globalBest = headerTask[1];

      if (st.MPI_TAG == TAG_STOP) break;

      PartialAssignment p;
      auto res = solver.solveFromPartial(p, globalBest);

      int header[2];
      header[0] = res.numColors;
      header[1] = (res.numColors > 0 && res.numColors < globalBest)
                      ? static_cast<int>(res.color.size())
                      : 0;

      MPI_Send(header, 2, MPI_INT, 0, TAG_RESULT, MPI_COMM_WORLD);

      std::uint64_t nodes = res.nodesExpanded;
      MPI_Send(&nodes, 1, MPI_UNSIGNED_LONG_LONG, 0, TAG_RESULT, MPI_COMM_WORLD);

      if (header[1] > 0) {
        MPI_Send(res.color.data(), header[1], MPI_INT, 0, TAG_RESULT, MPI_COMM_WORLD);
      }
    }
  }

  MPI_Finalize();
  return 0;
}