#ifndef BKTDSAT_H
#define BKTDSAT_H

#include "graph.h"

#include <cstdint>
#include <vector>

struct PartialAssignment {
  std::vector<int> vertices;
  std::vector<int> colors;
};

struct SolveResult {
  std::vector<int> color;
  int numColors = 0;
  std::uint64_t nodesExpanded = 0;
};

class DsaturBacktrackingSolver {
 public:
  explicit DsaturBacktrackingSolver(const Graph& g);

  SolveResult solve(int bestUpperBound);

  SolveResult solveFromPartial(const PartialAssignment& partial, int bestUpperBound);

 private:
  const Graph& g_;
  int n_ = 0;
  std::vector<int> degree_;

  std::vector<int> color_;
  std::vector<int> uncolored_;
  std::vector<int> posInUncolored_;

  std::vector<std::vector<int>> satColors_;
  std::vector<int> satDegree_;

  std::vector<int> bestColor_;
  int bestK_ = 0;

  std::uint64_t nodesExpanded_ = 0;

  void resetState();
  void applyPartial(const PartialAssignment& partial);

  int pickNextVertex() const;
  int usedColorsCount() const;
  void computeAvailableColors(int v, int limitK, std::vector<int>& out) const;

  void assignColor(int v, int c);
  std::vector<std::pair<int, bool>> updateSaturationOnAssign(int v, int c);

  void dfs(int currentMaxColor);
};

#endif