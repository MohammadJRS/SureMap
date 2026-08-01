/**
 * @file    bwt_builder.h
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
#pragma once

#include <omp.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "bwt.h"
#include "psascan_src/psascan.h"

/**
 * Construction side of the FM-index.  Everything needed to *query* an index
 * lives in BWT; this subclass only adds the (heavyweight) build step, so the
 * aligner never has to pull in pSAscan or OpenMP.
 *
 * The suffix array is produced by pSAscan (Karkkainen, Kempa & Puglisi, CPM
 * 2015) into a temporary file, streamed back in 40-bit units, and turned into
 * the BWT plus its rank structures.
 */
class BwtBuilder : public BWT {
public:
	std::vector<uint8_t> X;  //!< the text over the dense alphabet

	BwtBuilder() : BWT() {}

	BwtBuilder(uint8_t* T, uint32_t _n) : BWT() {
		n = _n;
		build(T, n);
	}

	/** Map the byte values that occur in T onto a dense alphabet 0..sigma-1. */
	void remap0(uint8_t* T, uint32_t n) {
		uint32_t i, j, size = 0;
		uint32_t freqs[size_uchar];

		for (i = 0; i < size_uchar; i++) freqs[i] = 0;
		for (i = 0; i < n; i++) if (freqs[T[i]]++ == 0) size++;

		sigma = size;

		// test if some character of T is zero, we already know that text[n-1]='\0'
		if (freqs[0] > 1) { i = 1; sigma++; }
		else i = 0;

		remap_reverse.assign(size, 0);
		for (j = 0; j < size_uchar; j++) {
			if (freqs[j] != 0) {
				remap[j] = i;
				remap_reverse[i++] = j;
			}
		}
		X.resize(n);
		for (i = 0; i < n - 1; i++)  // the last character must be zero
			X[i] = remap[T[i]];
		X[n - 1] = 0;
	}

	/**
	 * Build the index for text T of length n (T[n-1] must be the 0 sentinel).
	 * T is consumed: it is overwritten with the BWT and then released.
	 */
	void build(uint8_t* T, uint32_t n) {
		uint32_t prev, tmp;
		remap0(T, n);
		for (uint32_t i = 0; i < sigma; i++) {
			uint8_t ch = remap_reverse[i];
			if (ch == 'a' || ch == 'c' || ch == 'g' || ch == 't' || ch == 'n')
				bit[i].reset(n);
		}
		for (unsigned int i = 0; i < size_uchar + 1; i++) C[i] = 0;
		for (unsigned int i = 0; i < n; ++i) C[X[i]]++;
		prev = C[0];
		C[0] = 0;
		for (unsigned int i = 1; i < size_uchar + 1; i++) {
			tmp = C[i];
			C[i] = C[i - 1] + prev;
			prev = tmp;
		}

		// pSAscan reads the remapped text back from disk and writes the suffix
		// array out as a stream of 40-bit little-endian integers.
		std::string text_fname = "temp.ref";
		{
			std::ofstream fout(text_fname.c_str());
			for (unsigned int i = 0; i < n; i++)
				fout << (int)X[i];
			fout.flush();
		}

		long ram_use = 3072L << 20;
		std::string out_fname = text_fname + ".sa5";
		std::string gap_fname = out_fname;
		long max_threads = (long)omp_get_max_threads();
		std::cerr << "Building BWT and fmidx ...\n";
		pSAscan(text_fname, out_fname, gap_fname, ram_use, max_threads, true);

		FILE* fin = fopen(out_fname.c_str(), "rb");
		suffixes.resize((n + SA_SAMPLERATE - 1) / SA_SAMPLERATE);
		const int bufSize = (1 << 20) - 1;
		std::vector<unsigned char> buff(bufSize);
		long long curIdx = 0;
		while (true) {
			int readBytes = fread(buff.data(), sizeof(uint8_t), bufSize, fin);
			if (readBytes == 0)
				break;
			for (int i = 0; i < readBytes; i += 5) {
				long long val = 0;
				for (int j = i + 4; j >= i; j--)
					val = (val << 8) + buff[j];
				if (val == 0)
					T[curIdx] = 0;
				else
					T[curIdx] = remap_reverse[X[val - 1]];
				if (T[curIdx] == 0)
					zeroPos = curIdx;
				if (curIdx % SA_SAMPLERATE == 0)
					suffixes[curIdx / SA_SAMPLERATE] = val;
				curIdx++;
			}
		}
		fclose(fin);
		std::cerr << "done\n";

		for (uint32_t i = 0; i < n; i++) {
			uint8_t ch = T[i];
			if (ch == 'a' || ch == 'c' || ch == 'g' || ch == 't' || ch == 'n')
				bit[remap[T[i]]].setBit(i);
		}
		for (uint32_t i = 0; i < sigma; i++) {
			uint8_t ch = remap_reverse[i];
			if (ch == 'a' || ch == 'c' || ch == 'g' || ch == 't' || ch == 'n')
				bit[i].setSum();
		}
		bwt.set(T, n);
		delete[] T;
	}
};
