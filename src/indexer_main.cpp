/**
 * @file    indexer_main.cpp
 * @author  MohammadJavad Rezaei Seraji <mjrezaei (at) ce.sharif.edu>
 *
 * @section LICENCE
 *
 *
 * Copyright (C) 2017-2020
 *   MohammadJavad Rezaei Seraji <mjrezaei (at) ce.sharif.edu>
 *	 Seyed Abolfazl Motahari <motahari (at) sharif.edu
 *
 * Permission is hereby granted, free of charge, to any person
 * obtaining a copy of this software and associated documentation
 * files (the "Software"), to deal in the Software without
 * restriction, including without limitation the rights to use,
 * copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following
 * conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
 * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 * HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
 * WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
 * OTHER DEALINGS IN THE SOFTWARE.
 **/

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "index/bwt_builder.h"

namespace {

void printUsage(const char* program) {
	fprintf(stderr, "USAGE: %s <input> <outputFolder>\n", program);
	fprintf(stderr, "  input        : reference genome in fasta format\n");
	fprintf(stderr, "  outputFolder : directory the index files are written to\n");
	fprintf(stderr, "\n");
	fprintf(stderr, "Writes <outputFolder>/<input>.{rinfo,cinfo,fm,rev.fm}\n");
	fprintf(stderr, "\n");
	fprintf(stderr, "EXAMPLE: %s hg19.fa /path/to/index/\n", program);
	fprintf(stderr, "\n");
}

char toLower(char ch) {
	if (ch >= 'A' && ch <= 'Z')
		return 'a' + ch - 'A';
	return ch;
}

/** Basename of a path, i.e. everything after the last separator. */
std::string baseName(const std::string& path) {
	size_t pos = path.find_last_of("/\\");
	return (pos == std::string::npos) ? path : path.substr(pos + 1);
}

}  // namespace

int main(int argc, char** argv) {
	if (argc != 3) {
		printUsage(argv[0]);
		exit(EXIT_FAILURE);
	}

	std::string inname = argv[1];
	std::string outFolder = argv[2];
	if (outFolder.empty() || outFolder[outFolder.length() - 1] != '/')
		outFolder += '/';
	const std::string refPrefix = outFolder + baseName(inname);
	std::cout << refPrefix << std::endl;

	/* Concatenate every sequence in the fasta, remembering where each one starts. */
	unsigned int offSet = 0;
	std::vector<std::string> refNames;
	std::vector<unsigned int> refOffset;
	std::ifstream fin(inname.c_str());
	if (!fin) {
		std::cerr << "can not open " << inname << std::endl;
		exit(EXIT_FAILURE);
	}
	std::string line, Ref;
	while (fin >> line) {
		if (line[0] == '>') {
			refNames.push_back(line.substr(1));
			refOffset.push_back(offSet);
		} else {
			bool valid = true;
			for (size_t i = 0; i < line.length(); i++) {
				line[i] = toLower(line[i]);
				if (line[i] != 'a' && line[i] != 'c' && line[i] != 'g' && line[i] != 't' &&
				    line[i] != 'n')
					valid = false;
			}
			if (!valid)
				continue;
			Ref += line;
			offSet += line.length();
		}
	}

	/* Packed copy of the reference plus the chromosome table. */
	{
		uint8_t* T = new uint8_t[Ref.length()];
		for (uint32_t i = 0; i < Ref.length(); i++)
			T[i] = Ref[i];
		FILE* fout = fopen((refPrefix + ".rinfo").c_str(), "wb");
		std::ofstream fout2((refPrefix + ".cinfo").c_str());
		CompressedString ref;
		ref.set(T, Ref.length());
		ref.zeroPos = Ref.length();
		ref.save(fout);
		fclose(fout);
		delete[] T;
		for (size_t i = 0; i < refNames.size(); i++)
			fout2 << refNames[i] << ' ' << refOffset[i] << std::endl;
	}

	const uint32_t n = Ref.length();
	std::cerr << "ref len = " << n << std::endl;

	/* Forward BWT. */
	{
		uint8_t* T = new uint8_t[n + 100];
		for (unsigned int i = 0; i < n; i++)
			T[i] = Ref[i];
		T[n] = 0;
		std::cerr << "Building Forward BWT ...\n";
		BwtBuilder fm(T, n + 1);
		fm.save(refPrefix + ".fm");
	}
	std::cerr << "Forward bwt building is done!\n\n";

	/* Reverse BWT, used to extend a match to the right. */
	{
		uint8_t* T = new uint8_t[n + 100];
		unsigned int ptr = 0;
		for (long long i = (long long)n - 1; i >= 0; i--, ptr++)
			T[ptr] = Ref[i];
		T[n] = 0;
		std::cerr << "Building Reverse BWT ...\n";
		BwtBuilder rev(T, n + 1);
		rev.save(refPrefix + ".rev.fm");
	}
	std::cerr << "Reverse bwt building is done!\n";
	return EXIT_SUCCESS;
}
