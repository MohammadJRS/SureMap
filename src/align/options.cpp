#include "options.h"

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "globals.h"

void printUsage(const char* program) {
	fprintf(stderr, "\n");
	fprintf(stderr, "USAGE: %s <algorithm> [OPTIONS] <ref.fa> <query.fastq>\n", program);
	fprintf(stderr, "  algorithm  : short | hard | long                                [mandatory]\n");
	fprintf(stderr, "  ref.fa     : path to the reference the index was built from,\n");
	fprintf(stderr, "               i.e. the prefix of the .fm/.rev.fm/.rinfo/.cinfo files [mandatory]\n");
	fprintf(stderr, "  query.fastq: reads to align, in fastq format                    [mandatory]\n");
	fprintf(stderr, "\n  OPTIONS (short/hard unless noted):\n");
	fprintf(stderr, "\t -t <int>    number of threads                        [default: 1, max %d]\n", MAX_THREADS);
	fprintf(stderr, "\t -o <file>   output SAM file                          [default: report.sam]\n");
	fprintf(stderr, "\t -k <int>    max alignments reported per read         [default: 1]\n");
	fprintf(stderr, "\t -a          report every location found              [default: off]\n");
	fprintf(stderr, "\t -u          report only reads that map uniquely      [default: off]\n");
	fprintf(stderr, "\t -b          report the best alignment only           [default: off]\n");
	fprintf(stderr, "\t -g          allow insertions and deletions           [default: off]\n");
	fprintf(stderr, "\t -e <float>  expected error rate of the reads         [default: 0.05]\n");
	fprintf(stderr, "\t -v <int>    max edits allowed per read (overrides -e)\n");
	fprintf(stderr, "\t -m <mode>   fast | normal | sensitive | very-sensitive [default: normal]\n");
	fprintf(stderr, "\t -L <int>    fragment length of the global alignment  [default: 500] {long}\n");
	fprintf(stderr, "\nEXAMPLES:\n");
	fprintf(stderr, "  %s short -t 10 -e 0.1 -m fast -o out.sam /path/to/index/hg19.fa reads.fastq\n", program);
	fprintf(stderr, "  %s hard  -v 4 -k 10 -g -m sensitive -o out.sam /path/to/index/hg19.fa reads.fastq\n", program);
	fprintf(stderr, "  %s long  -t 30 -L 500 -o out.sam /path/to/index/hg19.fa pacbio.fastq\n", program);
	fprintf(stderr, "\n");
}

void parseOptions(int argc, char** argv, std::string& refPath, std::string& queryPath) {
	if (argc < 4) {
		printUsage(argv[0]);
		exit(EXIT_FAILURE);
	}
	std::vector<std::string> args(argv, argv + argc);

	opt.algorithm = args[1];
	if (opt.algorithm != "short" && opt.algorithm != "long" && opt.algorithm != "hard") {
		printUsage(argv[0]);
		exit(EXIT_FAILURE);
	}

	int argPtr = 2;
	bool isSetD = false;
	while (argPtr < argc && args[argPtr][0] == '-') {
		if (args[argPtr].length() != 2) {
			printUsage(argv[0]);
			exit(EXIT_FAILURE);
		}
		char option = args[argPtr][1];
		argPtr++;
		if (argPtr >= argc) {
			printUsage(argv[0]);
			exit(EXIT_FAILURE);
		}
		if (option == 'b') {
			opt.bestOne = 1;
			opt.maxReport = MAX_REPORTS;
			continue;
		} else if (option == 'g') {
			opt.gap = 1;
			continue;
		} else if (option == 'a') {
			opt.maxReport = MAX_REPORTS;
			continue;
		} else if (option == 'u') {
			opt.uniqueOption = 1;
			opt.maxReport = 2;
			continue;
		}
		std::string operand = args[argPtr++];
		if (option == 't')
			opt.threads = std::stoi(operand);
		else if (option == 'k')
			opt.maxReport = std::stoi(operand);
		else if (option == 'e')
			opt.noisePercent = std::stod(operand);
		else if (option == 'v') {
			opt.maxDiffEdit = std::stoi(operand);
			isSetD = true;
		} else if (option == 'L')
			opt.fragLen = std::stoi(operand);
		else if (option == 'o')
			opt.outputPath = operand;
		else if (option == 'm') {
			opt.sensitivity = operand;
			if (opt.sensitivity != "normal" && opt.sensitivity != "fast" &&
			    opt.sensitivity != "sensitive" && opt.sensitivity != "very-sensitive") {
				printUsage(argv[0]);
				exit(EXIT_FAILURE);
			}
		} else {
			printUsage(argv[0]);
			exit(EXIT_FAILURE);
		}
	}

	if (opt.noisePercent < 0 && !isSetD)
		opt.noisePercent = 0.05;
	if (opt.threads < 0)
		opt.threads = 1;
	if (opt.threads > MAX_THREADS)
		opt.threads = MAX_THREADS;

	if (argPtr < argc)
		refPath = args[argPtr++];
	if (argPtr < argc)
		queryPath = args[argPtr++];
	if (refPath.empty() || queryPath.empty()) {
		printUsage(argv[0]);
		exit(EXIT_FAILURE);
	}
}

void printOptions() {
	std::cerr << std::endl;
	std::cerr << "\t** Running options: **\n";
	std::cerr << "\tnumber of threads : " << opt.threads << std::endl;
	if (opt.algorithm != "long") {
		std::cerr << "\tmaximum number of alignment reports per read : " << opt.maxReport << std::endl;
		std::cerr << "\tbest one option = " << (opt.bestOne ? "enable" : "disable") << std::endl;
		if (opt.noisePercent >= 0)
			std::cerr << "\terror rate = " << opt.noisePercent << std::endl;
		if (opt.bestOne == 0 && opt.noisePercent < 0)
			std::cerr << "\tnumber of allowed mismatch: "
			          << (opt.maxDiffEdit == -1 ? 1 : opt.maxDiffEdit) << std::endl;
		std::cerr << "\tconsider indel in mapping: " << (opt.gap ? "Yes" : "No") << std::endl;
	}
	std::cerr << "\toutput sam file adress = " << opt.outputPath << std::endl;
}
