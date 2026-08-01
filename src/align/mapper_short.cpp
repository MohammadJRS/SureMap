#include "cigar.h"
#include "dna.h"
#include "mappers.h"
#include "search.h"

void applySensitivity() {
	if (opt.sensitivity == "fast")
		searchBudgetBase = 4, searchBudgetScale = 4;
	else if (opt.sensitivity == "normal" || opt.sensitivity == "sensitive")
		searchBudgetBase = 3, searchBudgetScale = 10;
	else
		searchBudgetBase = 1000, searchBudgetScale = 1000;
}

void shortReadsMapping(int tIdx, readMappingInfo& rm, int ii) {
	ThreadState& ts = threads[tIdx];
	std::string forward = rm.read;
	std::string reverse = reverseComplement(rm.read);
	ts.maxFailedTries = 1000;
	applySensitivity();

	std::vector<mappingInfo> mps = getAllMapping(tIdx, rm);
	if (ts.hitCount)
		ts.mappedReads++;
	for (size_t j = 0; j < mps.size(); j++) {
		if (mps[j].flag != 4) {
			mps[j].cigar = buildCigar(mps[j].refPos, (mps[j].flag == 0) ? forward : reverse,
			                          mps[j].acceptedValue, tIdx);
			mps[j].refPos = mps[j].refPos - mps[j].acceptedValue + mps[j].cigar.second;
		}
		mps[j].order = ii;
		ts.results.push_back(mps[j]);
	}
}
