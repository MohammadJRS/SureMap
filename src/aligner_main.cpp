/**
 * @file    aligner_main.cpp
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

#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>

#include "align/globals.h"
#include "align/options.h"
#include "align/runner.h"

int main(int argc, char** argv) {
	std::srand(unsigned(std::time(0)));

	std::string refArg, queryPath;
	parseOptions(argc, argv, refArg, queryPath);
	printOptions();
	initThreadStates(opt.threads);

	// truncate any previous output
	std::ofstream(opt.outputPath.c_str()).close();

	std::string refPrefix = findIndexPrefix(refArg);
	if (refPrefix.empty()) {
		std::cerr << "no index found for " << refArg
		          << " (expected a <prefix>.rinfo file next to it)\n";
		return EXIT_FAILURE;
	}
	loadRef(refPrefix);
	std::cerr << "--Ref loading is done!\n";
	fmIdx.load(refPrefix + ".fm");
	std::cerr << "--forward BWT loading is done!\n";
	revIdx.load(refPrefix + ".rev.fm");
	std::cerr << "--Reverse BWT loading is done!\n";
	totChar = fmIdx.sigma;

	alignFastq(queryPath);
	return EXIT_SUCCESS;
}
