#include <cstdlib>

#include "cigar.h"
#include "dna.h"
#include "mappers.h"
#include "search.h"

/**
 * Reads that other mappers give up on need many edits, which is far too
 * expensive to search for over the whole read at once.  Instead short seeds are
 * walked across the read until two of them land close enough together on the
 * genome to anchor it; only then is the full read re-searched, with a generous
 * error rate, around that anchor.
 *
 * `-m` controls how far apart the seeds are spaced: the more sensitive the
 * mode, the smaller the step and the more seeds get tried.
 */
void hardReadsMapping(int tIdx, readMappingInfo& Rm, int ii) {
	ThreadState& ts = threads[tIdx];
	const int part = 20;
	const int error = 1;
	int stepBase = 5;
	int step = stepBase;  // the first stride is always 5; `-m` only affects later ones
	int gapVal = 0;
	std::string forward = Rm.read;
	std::string reverse = reverseComplement(Rm.read);
	std::vector<mappingInfo> validMappings;
	std::vector<long long> checked;
	ts.maxFailedTries = 1000000;

	if (opt.sensitivity == "fast")
		stepBase = 6;
	else if (opt.sensitivity == "normal")
		stepBase = 5;
	else if (opt.sensitivity == "sensitive")
		stepBase = 3;
	else
		stepBase = 1;

	for (size_t i = 0; i + part <= Rm.read.length(); i += step) {
		std::string subRead = Rm.read.substr(i, part);
		std::string subQual = Rm.qual.substr(i, part);
		readMappingInfo rm(subRead, subQual, "0", 5, 0, 0, error, gapVal, 0, -1);
		std::vector<mappingInfo> allMp = getAllMapping(tIdx, rm);
		for (size_t K = 0; K < allMp.size(); K++) {
			mappingInfo curMp = allMp[K];
			if (curMp.flag == 4) {
				// Nothing here: widen the stride so we stop paying for barren regions.
				step += stepBase;
				continue;
			}
			bool alreadyTried = false;
			for (size_t k = 0; k < checked.size(); k++)
				if (llabs((long long)curMp.refPos - checked[k]) <= 2 * (long long)Rm.read.length()) {
					alreadyTried = true;
					break;
				}
			if (alreadyTried)
				continue;
			step = stepBase;
			for (size_t k = 0; k < validMappings.size(); k++) {
				if (validMappings[k].flag == curMp.flag &&
				    llabs((long long)curMp.refPos - (long long)validMappings[k].refPos) <=
				        (12 * (long long)Rm.read.length()) / 10) {
					checked.push_back(curMp.refPos);
					int FLAG = curMp.flag;
					long long appPos;
					if (FLAG == 0)
						appPos = curMp.refPos - (unsigned int)i;
					else
						appPos = curMp.refPos - (Rm.read.length() - i);
					buildCigar(appPos, (FLAG == 0) ? forward : reverse,
					           (20 * Rm.read.length()) / 100, tIdx);
					if (ts.cigarErrors <= 0.15 * Rm.read.length()) {
						ts.hitCount = 1;
						ts.mappedReads++;
						ts.maxFailedTries = 3;
						readMappingInfo full(forward, Rm.qual, Rm.readName, opt.maxReport, 0, 0, -1,
						                     1, 0, 0.15);
						std::vector<mappingInfo> mps = getAllMapping(tIdx, full);
						for (size_t j = 0; j < mps.size(); j++) {
							if (mps[j].flag != 4)
								mps[j].cigar = buildCigar(mps[j].refPos,
								                          (mps[j].flag == 0) ? forward : reverse,
								                          mps[j].acceptedValue, tIdx);
							mps[j].order = ii;
							ts.results.push_back(mps[j]);
						}
						return;
					}
					break;
				}
			}
			validMappings.push_back(curMp);
		}
	}

	mappingInfo mi(Rm.readName, Rm.read, 0, 0, 0, 4, Rm.qual);
	mi.order = ii;
	ts.results.push_back(mi);
}
