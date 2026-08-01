#include "runner.h"

#include <dirent.h>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>

#include "globals.h"
#include "mappers.h"
#include "sam_output.h"

namespace {

bool hasSuffix(const std::string& str, const std::string& suffix) {
	return str.length() >= suffix.length() &&
	       str.compare(str.length() - suffix.length(), suffix.length(), suffix) == 0;
}

bool hasPrefix(const std::string& str, const std::string& prefix) {
	return str.length() >= prefix.length() && str.substr(0, prefix.length()) == prefix;
}

void alignOneRead(int ii, int tIdx) {
	readMappingInfo rm(batch.seq[ii], batch.qual[ii], batch.name[ii], opt.maxReport, opt.bestOne,
	                   opt.maxDiffMismatch, opt.maxDiffEdit, opt.gap, opt.uniqueOption,
	                   opt.noisePercent);
	if (opt.algorithm == "hard")
		hardReadsMapping(tIdx, rm, ii);
	else if (opt.algorithm == "short")
		shortReadsMapping(tIdx, rm, ii);
	else
		longReadsMapping(tIdx, rm, ii);
}

/** Workers pull reads off the batch one at a time until it is exhausted. */
void threadLoop(int tIdx) {
	while (nextRead < batch.count) {
		readMutex.lock();
		long long selected = nextRead++;
		readMutex.unlock();
		if (selected < batch.count)
			alignOneRead(selected, tIdx);
	}
}

void alignBatch() {
	std::vector<std::thread> th;
	nextRead = 0;
	for (int i = 0; i < opt.threads; i++)
		th.push_back(std::thread(threadLoop, i));
	for (size_t i = 0; i < th.size(); i++)
		th[i].join();
}

/** Read up to one batch worth of reads; returns how many were read. */
long long readBatch(std::ifstream& fin, long long& totalBp, int& maxLen, int& generatedName) {
	std::string line;
	long long count = 0;
	totalBp = 0;
	maxLen = 0;
	while (getline(fin, line)) {
		if (line.length() == 0)
			break;
		if (line[0] == '@' && line.length() > 1) {
			std::istringstream sin(line.substr(1));
			std::string firstToken;
			sin >> firstToken;
			batch.name[count] = firstToken;
		} else {
			batch.name[count] = std::to_string(generatedName++);
		}
		getline(fin, line);
		for (size_t i = 0; i < line.length(); i++) {
			if (line[i] >= 'A' && line[i] <= 'Z')
				line[i] = 'a' + (line[i] - 'A');
			if (line[i] != 'a' && line[i] != 'c' && line[i] != 'g' && line[i] != 't')
				line[i] = 'a';
		}
		totalBp += line.length();
		maxLen = std::max(maxLen, (int)line.length());
		batch.seq[count] = line;
		getline(fin, line);  // '+' separator
		getline(fin, line);  // quality
		batch.qual[count++] = line;
		if (count >= MAX_BATCH_READS || totalBp > 100000000)
			break;
	}
	return count;
}

}  // namespace

std::string findIndexPrefix(const std::string& path) {
	int ptr = (int)path.length() - 1;
	while (ptr >= 0 && path[ptr] != '/' && path[ptr] != '\\')
		ptr--;
	std::string folderPath = path.substr(0, ptr + 1);
	std::string curPref = path.substr(ptr + 1);
	if (folderPath.empty())
		folderPath = "./";

	DIR* dir = opendir(folderPath.c_str());
	if (dir == NULL) {
		perror(folderPath.c_str());
		return "";
	}
	std::string found;
	struct dirent* ent;
	const std::string validSuf = ".rinfo";
	while ((ent = readdir(dir)) != NULL) {
		std::string curFilePath = ent->d_name;
		if (hasSuffix(curFilePath, validSuf) && hasPrefix(curFilePath, curPref)) {
			found = folderPath + curFilePath.substr(0, curFilePath.length() - validSuf.length());
			break;
		}
	}
	closedir(dir);
	return found;
}

void loadRef(const std::string& prefix) {
	std::string filename = prefix + ".rinfo";
	FILE* fin2 = fopen(filename.c_str(), "rb");
	if (fin2 == NULL) {
		std::cerr << "can not open index files\n";
		std::cerr << "Error: " << strerror(errno) << std::endl;
		exit(EXIT_FAILURE);
	}
	std::ifstream fin(prefix + ".cinfo");
	Ref.load(fin2);
	refLen = Ref.sz;
	std::cerr << "ref length = " << Ref.sz << std::endl;
	fclose(fin2);

	unsigned int pos;
	std::string tmp;
	while (fin >> tmp >> pos) {
		refNames.push_back(tmp);
		refOffSets.push_back(pos);
	}
	refOffSets.push_back(4000000000U);
}

void alignFastq(const std::string& fastqPath) {
	std::ifstream fin(fastqPath.c_str());
	if (!fin) {
		std::cerr << "can not open query file " << fastqPath << std::endl;
		exit(EXIT_FAILURE);
	}

	int generatedName = 0, lpNum = 0;
	auto T1 = std::chrono::high_resolution_clock::now();
	while (true) {
		long long totalBp = 0;
		int maxLen = 0;
		batch.count = readBatch(fin, totalBp, maxLen, generatedName);
		if (batch.count == 0)
			break;
		totalReads += batch.count;
		std::cerr << "\nProcessing " << batch.count << " reads  (" << totalBp << "bp)"
		          << "...\n";
		std::cerr << "max length = " << maxLen << std::endl;

		auto t1 = std::chrono::high_resolution_clock::now();
		alignBatch();
		auto t2 = std::chrono::high_resolution_clock::now();

		long long matched = 0;
		for (int i = 0; i < opt.threads; i++)
			matched += threads[i].mappedReads;
		auto dd = std::chrono::duration_cast<std::chrono::seconds>(t2 - t1);
		std::cerr << "###### " << lpNum++ << ": mapping time = " << dd.count()
		          << " seconds ######" << std::endl;
		std::cerr << "aligned reads : " << matched << "/" << totalReads << " -- "
		          << (double)matched * 100. / (double)totalReads << "%\n\n";
		flushResults();
	}
	auto T2 = std::chrono::high_resolution_clock::now();
	std::cerr << "Total time = "
	          << std::chrono::duration_cast<std::chrono::seconds>(T2 - T1).count() << "s"
	          << std::endl;
}
