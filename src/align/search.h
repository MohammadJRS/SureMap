/**
 * @file    search.h
 *
 * The core SureMap search: divide the read in half, map each half within half
 * the edit budget, and merge by extending the matched half over the other one
 * with a banded edit-distance DP driven along the FM-index.
 */
#pragma once

#include <string>
#include <vector>

#include "globals.h"
#include "types.h"

/** Reset the buffer that records the characters consumed by an extension. */
void resetExtensionBuffers(int tIdx);

/**
 * Divide-and-merge over read[leftIdx..rightIdx] with the given edit budget.
 * Recurses until the budget hits EXACT_MATCH_EDIT, then merges back up.
 */
bool topDownMapping(int leftIdx, int rightIdx, int editDistance, int leftToRight, int tIdx,
                    std::vector<pInterval> path, int curMask);

/** Map one read (both strands) and turn the surviving BWT rows into positions. */
std::vector<mappingInfo> getAllMapping(int tIdx, readMappingInfo& rm);
