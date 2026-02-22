#include "bktdsat_status.h"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <stdexcept>

DsaturBacktrackingSolverStatus::DsaturBacktrackingSolverStatus(const Graph& g, int rank)
    : g_(g), rank_(rank) {
  n_ = g_.numVertices();
  degree_.resize(static_cast<size_t>(n_));
  for (int v = 0; v < n_; ++v) degree_[static_cast<size_t>(v)] = g_.degree(v);
  resetState();
}

void DsaturBacktrackingSolverStatus::setStatusEveryNodes(std::uint64_t everyNodes) {
  if (everyNodes == 0) everyNodes = 1;
  statusEveryNodes_ = everyNodes;
}

void DsaturBacktrackingSolverStatus::setStatusEnabled(bool enabled) { statusEnabled_ = enabled; }

void DsaturBacktrackingSolverStatus::resetState() {
  color_.assign(static_cast<size_t>(n_), 0);
  bestColor_.assign(static_cast<size_t>(n_), 0);

  uncolored_.resize(static_cast<size_t>(n_));
  posInUncolored_.resize(static_cast<size_t>(n_));
  for (int v = 0; v < n_; ++v) {
    uncolored_[static_cast<size_t>(v)] = v;
    posInUncolored_[static_cast<size_t>(v)] = v;
  }

  satColors_.assign(static_cast<size_t>(n_), {});
  satDegree_.assign(static_cast<size_t>(n_), 0);

  nodesExpanded_ = 0;
}

SolveResult DsaturBacktrackingSolverStatus::solve(int bestUpperBound) {
  PartialAssignment empty;
  return solveFromPartial(empty, bestUpperBound);
}

void DsaturBacktrackingSolverStatus::applyPartial(const PartialAssignment& partial) {
  if (partial.vertices.size() != partial.colors.size()) {
    throw std::runtime_error("PartialAssignment: size mismatch");
  }
  for (size_t i = 0; i < partial.vertices.size(); ++i) {
    const int v = partial.vertices[i];
    const int c = partial.colors[i];
    if (v < 0 || v >= n_) throw std::runtime_error("PartialAssignment: vertex out of range");
    if (c <= 0) throw std::runtime_error("PartialAssignment: invalid color");
    for (int u : g_.neighbors(v)) {
      if (color_[static_cast<size_t>(u)] == c) {
        throw std::runtime_error("PartialAssignment: conflict detected");
      }
    }
    assignColor(v, c);
    updateSaturationOnAssign(v, c);
  }
}

SolveResult DsaturBacktrackingSolverStatus::solveFromPartial(const PartialAssignment& partial,
                                                            int bestUpperBound) {
  resetState();
  bestK_ = bestUpperBound;
  applyPartial(partial);
  bestColor_ = color_;

  int currentMaxColor = usedColorsCount();
  dfs(currentMaxColor);

  SolveResult r;
  r.color = bestColor_;
  r.numColors = bestK_;
  r.nodesExpanded = nodesExpanded_;
  return r;
}

int DsaturBacktrackingSolverStatus::usedColorsCount() const {
  int k = 0;
  for (int c : color_) k = std::max(k, c);
  return k;
}

int DsaturBacktrackingSolverStatus::pickNextVertex() const {
  int bestV = -1;
  int bestSat = -1;
  int bestDeg = -1;

  for (int v : uncolored_) {
    const int sat = satDegree_[static_cast<size_t>(v)];
    const int deg = degree_[static_cast<size_t>(v)];
    if (sat > bestSat || (sat == bestSat && deg > bestDeg)) {
      bestSat = sat;
      bestDeg = deg;
      bestV = v;
    }
  }
  return bestV;
}

void DsaturBacktrackingSolverStatus::computeAvailableColors(int v, int limitK,
                                                            std::vector<int>& out) const {
  out.clear();
  out.reserve(static_cast<size_t>(limitK));

  std::vector<char> used(static_cast<size_t>(limitK + 1), 0);
  for (int u : g_.neighbors(v)) {
    const int c = color_[static_cast<size_t>(u)];
    if (c > 0 && c <= limitK) used[static_cast<size_t>(c)] = 1;
  }
  for (int c = 1; c <= limitK; ++c) {
    if (!used[static_cast<size_t>(c)]) out.push_back(c);
  }
}

std::vector<std::pair<int, bool>> DsaturBacktrackingSolverStatus::updateSaturationOnAssign(int v,
                                                                                           int c) {
  std::vector<std::pair<int, bool>> undo;
  undo.reserve(g_.neighbors(v).size());

  for (int u : g_.neighbors(v)) {
    if (color_[static_cast<size_t>(u)] != 0) continue;
    auto& list = satColors_[static_cast<size_t>(u)];
    bool inserted = false;
    if (std::find(list.begin(), list.end(), c) == list.end()) {
      list.push_back(c);
      satDegree_[static_cast<size_t>(u)] += 1;
      inserted = true;
    }
    undo.emplace_back(u, inserted);
  }
  return undo;
}

void DsaturBacktrackingSolverStatus::assignColor(int v, int c) {
  color_[static_cast<size_t>(v)] = c;
  int pos = posInUncolored_[static_cast<size_t>(v)];
  if (pos >= 0) {
    int last = uncolored_.back();
    uncolored_[static_cast<size_t>(pos)] = last;
    posInUncolored_[static_cast<size_t>(last)] = pos;
    uncolored_.pop_back();
    posInUncolored_[static_cast<size_t>(v)] = -1;
  }
}

void DsaturBacktrackingSolverStatus::maybePrintStatus() {
  if (!statusEnabled_) return;
  if (statusEveryNodes_ == 0) return;
  if ((nodesExpanded_ % statusEveryNodes_) != 0) return;

  std::cerr << "[Rank " << rank_ << "] nodes=" << nodesExpanded_
            << " best=" << bestK_ << " uncolored=" << uncolored_.size() << std::endl;
}

void DsaturBacktrackingSolverStatus::dfs(int currentMaxColor) {
  ++nodesExpanded_;
  maybePrintStatus();

  if (uncolored_.empty()) {
    if (currentMaxColor < bestK_) {
      bestK_ = currentMaxColor;
      bestColor_ = color_;
      std::cerr << "[Rank " << rank_ << "] improved local best -> " << bestK_
                << " at nodes=" << nodesExpanded_ << std::endl;
    }
    return;
  }
  if (currentMaxColor >= bestK_) return;

  const int v = pickNextVertex();
  if (v < 0) return;

  std::vector<int> avail;
  computeAvailableColors(v, bestK_ - 1, avail);
  if (avail.empty()) return;

  for (int c : avail) {
    bool ok = true;
    for (int u : g_.neighbors(v)) {
      if (color_[static_cast<size_t>(u)] == c) {
        ok = false;
        break;
      }
    }
    if (!ok) continue;

    const int nextMax = std::max(currentMaxColor, c);

    auto satUndo = updateSaturationOnAssign(v, c);
    assignColor(v, c);
    dfs(nextMax);

    for (auto [u, inserted] : satUndo) {
      if (!inserted) continue;
      auto& list = satColors_[static_cast<size_t>(u)];
      auto it = std::find(list.begin(), list.end(), c);
      if (it != list.end()) {
        *it = list.back();
        list.pop_back();
        satDegree_[static_cast<size_t>(u)] -= 1;
      }
    }

    color_[static_cast<size_t>(v)] = 0;
    if (posInUncolored_[static_cast<size_t>(v)] == -1) {
      posInUncolored_[static_cast<size_t>(v)] = static_cast<int>(uncolored_.size());
      uncolored_.push_back(v);
    }
  }
}