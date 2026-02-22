#include "bktdsat.h"
#include "colorrtns.h"
#include "graph.h"
#include "maxclique.h"
#include "mysys.h"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr int TAG_TASK = 1;
constexpr int TAG_RESULT = 2;
constexpr int TAG_STOP = 3;

struct PackedTask {
  std::vector<int> data; // pairs (v,c) in flat form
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

void generateInitialTasks(const Graph& g, int depth, int initialUpperBound,
                          std::vector<PackedTask>& tasks) {
  struct State {
    PartialAssignment p;
    std::vector<int> color;
    std::vector<int> satDeg;
    std::vector<std::vector<int>> satColors;
    std::vector<int> uncolored;
    std::vector<int> pos;
    std::vector<int> degree;
  };

  const int n = g.numVertices();
  State st;
  st.color.assign(static_cast<size_t>(n), 0);
  st.satDeg.assign(static_cast<size_t>(n), 0);
  st.satColors.assign(static_cast<size_t>(n), {});
  st.uncolored.resize(static_cast<size_t>(n));
  st.pos.resize(static_cast<size_t>(n));
  st.degree.resize(static_cast<size_t>(n));
  for (int v = 0; v < n; ++v) {
    st.uncolored[static_cast<size_t>(v)] = v;
    st.pos[static_cast<size_t>(v)] = v;
    st.degree[static_cast<size_t>(v)] = g.degree(v);
  }

  auto pickNext = [&](const State& s) {
    int bestV = -1;
    int bestSat = -1;
    int bestDeg = -1;
    for (int v : s.uncolored) {
      const int sat = s.satDeg[static_cast<size_t>(v)];
      const int deg = s.degree[static_cast<size_t>(v)];
      if (sat > bestSat || (sat == bestSat && deg > bestDeg)) {
        bestSat = sat;
        bestDeg = deg;
        bestV = v;
      }
    }
    return bestV;
  };

  auto availableColors = [&](const State& s, int v, int limitK, std::vector<int>& out) {
    out.clear();
    std::vector<char> used(static_cast<size_t>(limitK + 1), 0);
    for (int u : g.neighbors(v)) {
      int c = s.color[static_cast<size_t>(u)];
      if (c > 0 && c <= limitK) used[static_cast<size_t>(c)] = 1;
    }
    for (int c = 1; c <= limitK; ++c) {
      if (!used[static_cast<size_t>(c)]) out.push_back(c);
    }
  };

  auto assign = [&](State& s, int v, int c, std::vector<std::pair<int, bool>>& undo) {
    s.color[static_cast<size_t>(v)] = c;
    int pos = s.pos[static_cast<size_t>(v)];
    int last = s.uncolored.back();
    s.uncolored[static_cast<size_t>(pos)] = last;
    s.pos[static_cast<size_t>(last)] = pos;
    s.uncolored.pop_back();
    s.pos[static_cast<size_t>(v)] = -1;

    undo.clear();
    for (int u : g.neighbors(v)) {
      if (s.color[static_cast<size_t>(u)] != 0) continue;
      auto& list = s.satColors[static_cast<size_t>(u)];
      bool inserted = false;
      if (std::find(list.begin(), list.end(), c) == list.end()) {
        list.push_back(c);
        s.satDeg[static_cast<size_t>(u)] += 1;
        inserted = true;
      }
      undo.emplace_back(u, inserted);
    }
  };

  auto unassign = [&](State& s, int v, int c, const std::vector<std::pair<int, bool>>& undo) {
    for (auto [u, inserted] : undo) {
      if (!inserted) continue;
      auto& list = s.satColors[static_cast<size_t>(u)];
      auto it = std::find(list.begin(), list.end(), c);
      if (it != list.end()) {
        *it = list.back();
        list.pop_back();
        s.satDeg[static_cast<size_t>(u)] -= 1;
      }
    }
    s.color[static_cast<size_t>(v)] = 0;
    s.pos[static_cast<size_t>(v)] = static_cast<int>(s.uncolored.size());
    s.uncolored.push_back(v);
  };

  std::function<void(State&, int)> rec = [&](State& s, int d) {
    if (d == depth) {
      tasks.push_back(makeTask(s.p));
      return;
    }
    if (s.uncolored.empty()) {
      tasks.push_back(makeTask(s.p));
      return;
    }
    const int v = pickNext(s);
    std::vector<int> avail;
    availableColors(s, v, initialUpperBound - 1, avail);
    if (avail.empty()) return;

    for (int c : avail) {
      bool ok = true;
      for (int u : g.neighbors(v)) {
        if (s.color[static_cast<size_t>(u)] == c) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;

      std::vector<std::pair<int, bool>> undo;
      assign(s, v, c, undo);
      s.p.vertices.push_back(v);
      s.p.colors.push_back(c);

      rec(s, d + 1);

      s.p.vertices.pop_back();
      s.p.colors.pop_back();
      unassign(s, v, c, undo);
    }
  };

  rec(st, 0);
  if (tasks.empty()) tasks.push_back(makeTask(PartialAssignment{}));
}

int parseIntArg(int argc, char** argv, const char* key, int def) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], key) == 0) return std::atoi(argv[i + 1]);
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
          << "USAGE: mpirun -np <P> BacktrackingDSatur <graph_file> [options]\n"
          << "Options:\n"
          << "  -depth <int>   task prefix depth (default 2)\n"
          << "  -ub <int>      initial upper bound (0 = greedy)\n";
    }
    MPI_Finalize();
    return 1;
  }

  std::string graphPath = argv[1];
  int depth = parseIntArg(argc, argv, "-depth", 2);
  int ubArg = parseIntArg(argc, argv, "-ub", 0);
  if (depth < 0) depth = 0;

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
    DsaturBacktrackingSolver solver(g);
    auto res = solver.solve(initialUpperBound);
    std::cerr << "Best colors: " << res.numColors << "  nodes=" << res.nodesExpanded << "\n";
    MPI_Finalize();
    return 0;
  }

  if (rank == 0) {
    std::vector<PackedTask> tasks;
    generateInitialTasks(g, depth, initialUpperBound, tasks);

    std::int64_t nextTask = 0;
    int activeWorkers = size - 1;

    int globalBest = initialUpperBound;
    std::uint64_t totalNodes = 0;

    for (int w = 1; w < size; ++w) {
      if (nextTask < static_cast<std::int64_t>(tasks.size())) {
        auto& t = tasks[static_cast<size_t>(nextTask++)];
        int headerTask[2];
        headerTask[0] = static_cast<int>(t.data.size());
        headerTask[1] = globalBest;
        MPI_Send(headerTask, 2, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
        if (headerTask[0] > 0) {
          MPI_Send(t.data.data(), headerTask[0], MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
        }
      } else {
        int headerStop[2] = {0, globalBest};
        MPI_Send(headerStop, 2, MPI_INT, w, TAG_STOP, MPI_COMM_WORLD);
        --activeWorkers;
      }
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
      totalNodes += nodes;

      if (bestK > 0 && bestK < globalBest) {
        globalBest = bestK;
        std::cerr << "Improved global best: " << globalBest << " (from worker " << src
                  << ")  totalNodes=" << totalNodes << "\n";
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

      if (nextTask < static_cast<std::int64_t>(tasks.size())) {
        auto& t = tasks[static_cast<size_t>(nextTask++)];
        int headerTask[2];
        headerTask[0] = static_cast<int>(t.data.size());
        headerTask[1] = globalBest;
        MPI_Send(headerTask, 2, MPI_INT, src, TAG_TASK, MPI_COMM_WORLD);
        if (headerTask[0] > 0) {
          MPI_Send(t.data.data(), headerTask[0], MPI_INT, src, TAG_TASK, MPI_COMM_WORLD);
        }
      } else {
        int headerStop[2] = {0, globalBest};
        MPI_Send(headerStop, 2, MPI_INT, src, TAG_STOP, MPI_COMM_WORLD);
        --activeWorkers;
      }
    }

    std::cerr << "Finished. Best colors: " << globalBest << "  totalNodes=" << totalNodes << "\n";
  } else {
    DsaturBacktrackingSolver solver(g);
    int globalBest = initialUpperBound;

    while (true) {
      MPI_Status st;
      int headerTask[2] = {0, 0};
      MPI_Recv(headerTask, 2, MPI_INT, 0, MPI_ANY_TAG, MPI_COMM_WORLD, &st);

      int len = headerTask[0];
      globalBest = headerTask[1];

      if (st.MPI_TAG == TAG_STOP) break;

      std::vector<int> data;
      if (len > 0) {
        data.resize(static_cast<size_t>(len));
        MPI_Recv(data.data(), len, MPI_INT, 0, TAG_TASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      }

      PartialAssignment p = parseTask(data);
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