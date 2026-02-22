#include "graph.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

Graph::Graph(int n) : n_(n), m_(0), adj_(static_cast<size_t>(n)) {}

int Graph::numVertices() const { return n_; }

std::int64_t Graph::numEdges() const { return m_; }

const std::vector<int>& Graph::neighbors(int v) const { return adj_.at(static_cast<size_t>(v)); }

int Graph::degree(int v) const { return static_cast<int>(adj_.at(static_cast<size_t>(v)).size()); }

void Graph::addEdge(int u, int v) {
  if (u == v) return;
  if (u < 0 || v < 0 || u >= n_ || v >= n_) {
    throw std::out_of_range("addEdge: vertex out of range");
  }
  adj_[static_cast<size_t>(u)].push_back(v);
  adj_[static_cast<size_t>(v)].push_back(u);
  ++m_;
}

static bool isCommentOrEmpty(const std::string& line) {
  for (char ch : line) {
    if (std::isspace(static_cast<unsigned char>(ch))) continue;
    return ch == 'c' || ch == '#';
  }
  return true;
}

Graph Graph::loadFromFile(const std::string& path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("Cannot open graph file: " + path);
  }

  bool hasDimacsHeader = false;
  int n = -1;
  std::vector<std::pair<int, int>> edges;
  edges.reserve(1 << 20);

  int minV = std::numeric_limits<int>::max();
  int maxV = std::numeric_limits<int>::min();

  std::string line;
  while (std::getline(in, line)) {
    if (isCommentOrEmpty(line)) continue;
    std::istringstream ss(line);
    std::string tag;
    ss >> tag;
    if (!ss) continue;

    if (tag == "p") {
      std::string kind;
      int m;
      ss >> kind >> n >> m;
      if (!ss || n <= 0) {
        throw std::runtime_error("Invalid DIMACS header in: " + path);
      }
      hasDimacsHeader = true;
      continue;
    }
    if (tag == "e") {
      int u, v;
      ss >> u >> v;
      if (!ss) throw std::runtime_error("Invalid DIMACS edge line in: " + path);
      edges.emplace_back(u, v);
      minV = std::min(minV, std::min(u, v));
      maxV = std::max(maxV, std::max(u, v));
      continue;
    }

    char* endPtr = nullptr;
    long uLong = std::strtol(tag.c_str(), &endPtr, 10);
    if (*endPtr != '\0') {
      throw std::runtime_error("Unsupported line in graph file: " + line);
    }
    int u = static_cast<int>(uLong);
    int v;
    ss >> v;
    if (!ss) throw std::runtime_error("Invalid edge list line in: " + path);
    edges.emplace_back(u, v);
    minV = std::min(minV, std::min(u, v));
    maxV = std::max(maxV, std::max(u, v));
  }

  if (edges.empty()) {
    throw std::runtime_error("Graph file contains no edges: " + path);
  }

  int base = 0;
  if (minV == 1) base = 1;
  if (minV == 0) base = 0;
  if (minV < 0) throw std::runtime_error("Negative vertex ids are not supported");

  if (!hasDimacsHeader) {
    n = (maxV - base) + 1;
  }
  if (n <= 0) throw std::runtime_error("Could not determine number of vertices");

  Graph g(n);
  for (auto [uRaw, vRaw] : edges) {
    int u = uRaw - base;
    int v = vRaw - base;
    if (u < 0 || v < 0 || u >= n || v >= n) {
      throw std::runtime_error("Edge vertex out of range after normalization");
    }
    g.addEdge(u, v);
  }

  for (int v = 0; v < n; ++v) {
    auto& nbrs = g.adj_[static_cast<size_t>(v)];
    std::sort(nbrs.begin(), nbrs.end());
    nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
  }
  return g;
}