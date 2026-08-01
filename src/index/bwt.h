/**
 * @file    bwt.h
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

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "CompressedString.h"

/** Size of the byte-value remap table. */
const int size_uchar = 200;
/** Number of per-character rank structures kept in an index. */
const int MAXALPH = 10;

/**
 * FM-index over a reference genome: the BWT of the text plus the rank
 * structures needed to walk it backwards.
 *
 * This is the query side of the index.  SureMap-Indexer builds one with
 * BwtBuilder (bwt_builder.h) and serialises it; the aligner only ever calls
 * load() and the three search primitives at the bottom of the class.
 *
 * Instances are large and are never copied, only referenced.
 */
class BWT {
public:
	uint32_t zeroPos;                    //!< BWT row holding the sentinel
	uint8_t remap[size_uchar];           //!< byte value -> dense alphabet id
	uint32_t sigma;                      //!< alphabet size
	std::vector<uint8_t> remap_reverse;  //!< dense alphabet id -> byte value
	uint32_t n;                          //!< text length, sentinel included
	uint32_t C[size_uchar + 1];          //!< first BWT row starting with each symbol
	std::vector<uint32_t> suffixes;      //!< suffix array, sampled every SA_SAMPLERATE
	BitArray bit[MAXALPH];               //!< per-symbol rank over the BWT
	CompressedString bwt;

	BWT() : zeroPos(0), sigma(0), n(0) {
		for (int i = 0; i < size_uchar; i++) remap[i] = 0;
		for (int i = 0; i <= size_uchar; i++) C[i] = 0;
	}

	BWT(const BWT&) = delete;
	BWT& operator=(const BWT&) = delete;

	void load(const std::string& filename) {
		FILE* fin = fopen(filename.c_str(), "rb");
		if (fin == nullptr) {
			fprintf(stderr, "can not open index file %s\n", filename.c_str());
			exit(EXIT_FAILURE);
		}
		size_t rd = 0;
		rd += fread(remap, sizeof(uint8_t), size_uchar, fin);
		rd += fread(&sigma, sizeof(uint32_t), 1, fin);
		remap_reverse.resize(sigma);
		rd += fread(remap_reverse.data(), sizeof(uint8_t), sigma, fin);
		rd += fread(&n, sizeof(uint32_t), 1, fin);
		rd += fread(C, sizeof(uint32_t), size_uchar, fin);
		suffixes.resize(sampleCount());
		rd += fread(suffixes.data(), sizeof(uint32_t), sampleCount(), fin);
		rd += fread(&zeroPos, sizeof(uint32_t), 1, fin);
		(void)rd;
		for (int i = 0; i < MAXALPH; i++)
			bit[i].load(fin);
		bwt.load(fin);
		fclose(fin);
	}

	void save(const std::string& filename) const {
		FILE* fout = fopen(filename.c_str(), "wb");
		if (fout == nullptr) {
			fprintf(stderr, "can not write index file %s\n", filename.c_str());
			exit(EXIT_FAILURE);
		}
		fwrite(remap, sizeof(uint8_t), size_uchar, fout);
		fwrite(&sigma, sizeof(uint32_t), 1, fout);
		fwrite(remap_reverse.data(), sizeof(uint8_t), sigma, fout);
		fwrite(&n, sizeof(uint32_t), 1, fout);
		fwrite(C, sizeof(uint32_t), size_uchar, fout);
		fwrite(suffixes.data(), sizeof(uint32_t), sampleCount(), fout);
		fwrite(&zeroPos, sizeof(uint32_t), 1, fout);
		for (int i = 0; i < MAXALPH; i++)
			bit[i].save(fout);
		bwt.save(fout);
		fclose(fout);
	}

	/** Character of the BWT at row `pos`; 0 marks the sentinel row. */
	inline uint8_t charAt(uint32_t pos) const {
		if (pos == zeroPos)
			return 0;
		if (bwt.sz)
			return bwt.charAt(pos);
		for (int i = 0; i < 4; i++) {
			const char base = CompressedString::baseFor(i);
			if (bit[remap[(uint8_t)base]].getPos(pos))
				return base;
		}
		return 'n';
	}

	/** Text position of BWT row `idx`, resolved through the sampled suffix array. */
	uint32_t locateRow(uint32_t idx) const {
		int dist = 0;
		while (idx & (SA_SAMPLERATE - 1)) {
			uint8_t ch = charAt(idx);
			if (ch == 0)
				return dist;
			int id = remap[ch];
			idx = C[id] + bit[id].getRank(idx) - 1;
			dist++;
		}
		uint32_t ret = (suffixes[idx / SA_SAMPLERATE] + dist);
		if (ret >= n)
			ret %= n;
		return ret;
	}

	/** One step of backward search: narrow rows [l, r] to those preceded by `c`. */
	void updateInterval(uint32_t& l, uint32_t& r, uint8_t c) const {
		if (l == 0)
			l = C[c];
		else
			l = C[c] + bit[c].getRank(l - 1);
		r = C[c] + bit[c].getRank(r) - 1;
	}

private:
	uint32_t sampleCount() const { return (n + SA_SAMPLERATE - 1) / SA_SAMPLERATE; }
};
