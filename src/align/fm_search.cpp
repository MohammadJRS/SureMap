#include "fm_search.h"

#include <algorithm>

int minEditBound(int leftIdx, int rightIdx, int tIdx) {
	ThreadState& ts = threads[tIdx];
	unsigned int lb = 0, rb = fmIdx.n - 1;
	int z = 0;
	for (int i = leftIdx; i <= rightIdx; i++) {
		int id = fmIdx.remap[(uint8_t)ts.read[i]];
		revIdx.updateInterval(lb, rb, id);
		if (lb > rb) {
			z++;
			lb = 0, rb = fmIdx.n - 1;
		}
	}
	return z;
}

puu toForwardInterval(int tIdx) {
	ThreadState& ts = threads[tIdx];
	unsigned int tl = 0, tr = fmIdx.n - 1;
	for (int i = ts.extRight - 1; i >= ts.extLeft; i--) {
		int id = fmIdx.remap[ts.extension[i]];
		fmIdx.updateInterval(tl, tr, id);
	}
	return puu(tl, tr);
}

puu toReverseInterval(int tIdx) {
	ThreadState& ts = threads[tIdx];
	unsigned int tl = 0, tr = fmIdx.n - 1;
	for (int i = ts.extLeft; i < ts.extRight; i++) {
		int id = fmIdx.remap[ts.extension[i]];
		revIdx.updateInterval(tl, tr, id);
	}
	return puu(tl, tr);
}

puu nextInterval(const bwtNode& cur, const BWT& fm, int id) {
	unsigned int tl = cur.first;
	unsigned int tr = cur.second;
	fm.updateInterval(tl, tr, id);
	return puu(tl, tr);
}

void collectExactSeeds(std::string q, bool reversed, int tIdx, const BWT& fm) {
	if (reversed)
		std::reverse(q.begin(), q.end());
	unsigned int lb = 0, rb = fm.n - 1;
	for (size_t i = 0; i < q.length(); i++) {
		fm.updateInterval(lb, rb, fm.remap[(uint8_t)q[i]]);
		if (lb > rb)
			break;
	}
	if (lb <= rb)
		threads[tIdx].seeds.push_back(bwtNode(lb, rb, q.length(), 0));
}

void buildDArray(int leftIdx, int rightIdx, int st, int dir, int tIdx, int DArr[], const BWT& fm, int D) {
	ThreadState& ts = threads[tIdx];
	unsigned int lb = 0, rb = fm.n - 1;
	int len = rightIdx - leftIdx + 1;
	for (int i = 0; i < len; i++)
		DArr[i] = D + 1;
	int z = 0, idx = 0;
	for (int I = st; (I >= leftIdx && I <= rightIdx); I += dir, idx++) {
		int i = fmIdx.remap[(uint8_t)ts.read[I]];
		fm.updateInterval(lb, rb, i);
		if (lb > rb) {
			z++;
			lb = 0, rb = fm.n - 1;
		}
		DArr[idx] = z;
	}
}
