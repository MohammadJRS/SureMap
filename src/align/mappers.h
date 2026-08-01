/**
 * @file    mappers.h
 *
 * The three algorithms exposed on the command line.  Each takes a read, drives
 * the search in search.h, and appends SAM-ready records to the worker's result
 * list.  `ii` is the read's index in the current batch and fixes output order.
 */
#pragma once

#include "globals.h"
#include "types.h"

/** `short`: whole-read search within a fixed mismatch/edit budget. */
void shortReadsMapping(int tIdx, readMappingInfo& rm, int ii);

/** `hard`: anchor with small seeds first, then re-search the read around the anchor. */
void hardReadsMapping(int tIdx, readMappingInfo& rm, int ii);

/** `long`: anchor with many short seeds, then stitch a fragment-wise global alignment. */
void longReadsMapping(int tIdx, readMappingInfo& rm, int ii);

/** Translate `-m` into the search budget the DP uses to abandon subtrees. */
void applySensitivity();
