#ifndef MAXCLIQUE_H
#define MAXCLIQUE_H

#include "graph.h"

// A fast heuristic lower bound for chromatic number via greedy clique construction.
// Returns the size of a found clique (not guaranteed maximum).
int greedyCliqueLowerBound(const Graph& g);

#endif