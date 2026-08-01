#include "globals.h"

#include <cstring>

BWT fmIdx, revIdx;
CompressedString Ref;
std::vector<std::string> refNames;
std::vector<uint32_t> refOffSets;
unsigned int refLen = 0;
int totChar = 0;

Options opt;

int searchBudgetBase = 20;
int searchBudgetScale = 10;

ReadBatch batch;
long long totalReads = 0;
long long nextRead = 0;
std::mutex readMutex;

ThreadState* threads = NULL;

ThreadState::ThreadState() {
	extension.assign((size_t)MAX_READ_LEN * 4, 0);
	searchAttempts.assign(MAX_MASK * 4 + 1, 0);
	failedDepth_ = new int[(size_t)MAX_MASK * MAX_MASK];
	memset(failedDepth_, 0, sizeof(int) * (size_t)MAX_MASK * MAX_MASK);
}

ThreadState::~ThreadState() {
	delete[] failedDepth_;
}

void initThreadStates(int count) {
	threads = new ThreadState[count];
}
