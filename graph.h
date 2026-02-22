#ifndef GRAPH_H
#define GRAPH_H

#include <cstdint>
#include <string>
#include <vector>

class Graph {
 public:
  Graph() = default;
  explicit Graph(int n);

  int numVertices() const;
  std::int64_t numEdges() const;
  const std::vector<int>& neighbors(int v) const;
  int degree(int v) const;

  void addEdge(int u, int v);

  // Supports DIMACS ("p edge n m" + "e u v") and plain edge list "u v".
  // Vertices may be 0-based or 1-based; the loader detects and normalizes.
  static Graph loadFromFile(const std::string& path);

 private:
  int n_ = 0;
  std::int64_t m_ = 0;
  std::vector<std::vector<int>> adj_;
};

#endif