#include "sam_output.h"

#include <algorithm>
#include <fstream>
#include <vector>

#include "globals.h"

psu refPosition(uint32_t offset) {
	size_t idx = 0;
	for (idx = 0; idx + 1 < refNames.size(); idx++)
		if (offset >= refOffSets[idx] && offset < refOffSets[idx + 1])
			break;
	return psu(refNames[idx], offset - refOffSets[idx] + 1);
}

std::string samFormatString(const mappingInfo& mi) {
	std::string ret;
	ret += ((mi.qName.length() > 0) ? mi.qName : "*") + '\t';  // QNAME
	ret += std::to_string(mi.flag) + '\t';                     // FLAG
	if (mi.flag == 4) {
		ret += ("*\t0\t255\t*\t*\t0\t0\t" + mi.read + "\t*");
		return ret;
	}
	psu ps = refPosition(mi.refPos);
	ret += ps.first + '\t';                 // RNAME
	ret += std::to_string(ps.second) + '\t';  // POS
	ret += "255\t";                         // MAPQ
	ret += mi.cigar.first + '\t';           // CIGAR
	ret += "*\t";                           // RNEXT
	ret += "0\t";                           // PNEXT
	ret += "0\t";                           // TLEN
	ret += mi.read + '\t';                  // SEQ
	ret += (mi.QC == "") ? "*" : mi.QC;     // QUAL
	return ret;
}

void flushResults() {
	std::vector<mappingInfo> toWrite;
	for (int i = 0; i < opt.threads; i++) {
		for (size_t j = 0; j < threads[i].results.size(); j++)
			toWrite.push_back(threads[i].results[j]);
		threads[i].results.clear();
	}
	std::sort(toWrite.begin(), toWrite.end());

	std::ofstream fout;
	fout.open(opt.outputPath.c_str(), std::ofstream::out | std::ofstream::app);
	for (size_t i = 0; i < toWrite.size(); i++)
		fout << samFormatString(toWrite[i]) << '\n';
	fout.close();
}
