/**
 * @file    globals.h
 *
 * Process-wide state: the loaded index, the run's options, the batch of reads
 * currently in memory, and the per-thread scratch space the search runs on.
 *
 * The search is written as free functions that take a thread id, so anything
 * they mutate has to be reachable from that id; ThreadState is where it lives.
 * Only as many as `-t` asks for are allocated, which matters because each one
 * owns a multi-megabyte row cache.
 */
#pragma once

#include <map>
#include <mutex>
#include <string>
#include <vector>

#include "../index/bwt.h"
#include "common.h"
#include "row_cache.h"
#include "types.h"

/* ------------------------------------------------------------------ index */

extern BWT fmIdx;   //!< FM-index of the reference
extern BWT revIdx;  //!< FM-index of the reversed reference (forward extension)
extern CompressedString Ref;
extern std::vector<std::string> refNames;
extern std::vector<uint32_t> refOffSets;
extern unsigned int refLen;
extern int totChar;  //!< alphabet size of the index

/* ---------------------------------------------------------------- options */

/** Everything the command line can set, resolved once before alignment starts. */
struct Options {
	std::string algorithm;              //!< short | hard | long
	std::string sensitivity = "normal"; //!< fast | normal | sensitive | very-sensitive
	std::string outputPath = "report.sam";
	int threads = 1;
	int maxReport = 1;
	int bestOne = 0;
	int maxDiffMismatch = 1;
	int maxDiffEdit = 1;
	int gap = 0;
	int uniqueOption = 0;
	double noisePercent = -0.1;
	int fragLen = 500;      //!< `-L`, fragment length of the long-read global alignment
	int longReadNoise = 30; //!< assumed percentage error rate of long reads
};

extern Options opt;

/**
 * Budget controlling how long the search keeps exploring a subtree that has
 * not produced a hit; see searchAttempts in ThreadState.  Set per algorithm.
 */
extern int searchBudgetBase;
extern int searchBudgetScale;

/** Edit budget at which the divide-and-merge recursion bottoms out in exact matching. */
const int EXACT_MATCH_EDIT = 0;

/* ------------------------------------------------------------ read batch */

/** Reads currently in memory; the aligner refills this until the fastq runs out. */
struct ReadBatch {
	std::vector<std::string> name, seq, qual;
	long long count = 0;

	ReadBatch() : name(MAX_BATCH_READS + 1000), seq(MAX_BATCH_READS + 1000),
	              qual(MAX_BATCH_READS + 1000) {}
};

extern ReadBatch batch;
extern long long totalReads;
extern long long nextRead;  //!< index of the next read to be claimed by a worker
extern std::mutex readMutex;

/* --------------------------------------------------------- thread state */

/** Per-worker scratch space plus the per-read settings the search reads back. */
struct ThreadState {
	/* settings for the read being aligned */
	std::string read;
	int maxReport = 1;
	int bestOne = 0;
	int maxDiffMismatch = 1;
	int maxDiffEdit = 1;
	int gap = 0;
	int uniqueOption = 0;
	double noisePercent = -1.0;
	int maxFailedTries = 1000;
	int direction = 0;  //!< 0 forward strand, 1 reverse complement

	/* search scratch */
	std::vector<bwtNode> seeds;  //!< exact-match intervals found at a leaf
	std::vector<bwtNode> hits;   //!< accepted alignments for this read
	int hitCount = 0;
	bool forceStop = false;

	/** Characters consumed so far, written outwards from the middle. */
	std::vector<unsigned char> extension;
	int extLeft = 0, extRight = 0;

	/** How often each node of the recursion tree was searched without a hit. */
	std::vector<unsigned int> searchAttempts;

	/** Memoised DP row transitions; private to this worker, reset per read. */
	RowCache cache;

	/* results */
	std::vector<mappingInfo> results;
	long long mappedReads = 0;
	int cigarErrors = 0;  //!< edits in the last CIGAR built by buildCigar()

	ThreadState();
	~ThreadState();

	/** Smallest edit value at which (mask, row) has already failed. */
	int& failedDepth(int mask, int row) { return failedDepth_[(size_t)mask * MAX_MASK + row]; }

	std::map<pii, int> failedTry[MAX_MASK];

private:
	ThreadState(const ThreadState&);
	ThreadState& operator=(const ThreadState&);

	int* failedDepth_;
};

/** One entry per worker, allocated once the option parser knows `-t`. */
extern ThreadState* threads;

void initThreadStates(int count);
