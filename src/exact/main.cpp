/**
 * @file    main.cpp
 *
 * suremap: lossless short-read mapping.
 */
#include <getopt.h>
#include <zlib.h>

#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <thread>

#include "mapper.h"

namespace {

typedef std::chrono::steady_clock Clock;

double secondsSince(Clock::time_point t) {
	return std::chrono::duration<double>(Clock::now() - t).count();
}

struct Read {
	std::string name, seq, qual;
};

class ReadFile {
public:
	explicit ReadFile(const std::string& path) : in(gzopen(path.c_str(), "rb")) {
		if (!in) throw std::runtime_error("cannot open " + path);
		gzbuffer(in, 1 << 20);
	}
	~ReadFile() { gzclose(in); }

	bool next(Read& r) {
		std::string plus;
		do {
			if (!line(r.name)) return false;
		} while (r.name.empty());
		const char type = r.name[0];
		if (type != '@' && type != '>') throw std::runtime_error("reads are not FASTA or FASTQ");
		r.name = r.name.substr(1, r.name.find_first_of(" \t") - 1);
		if (r.name.size() > 2 && r.name[r.name.size() - 2] == '/') r.name.resize(r.name.size() - 2);
		if (!line(r.seq)) throw std::runtime_error("truncated record " + r.name);
		r.qual.clear();
		if (type == '@' && (!line(plus) || !line(r.qual) || r.qual.size() != r.seq.size()))
			throw std::runtime_error("malformed FASTQ record " + r.name);
		return true;
	}

private:
	gzFile in;

	bool line(std::string& s) {
		s.clear();
		char buf[4096];
		while (gzgets(in, buf, sizeof(buf))) {
			size_t l = strlen(buf);
			const bool end = l && buf[l - 1] == '\n';
			while (l && (buf[l - 1] == '\n' || buf[l - 1] == '\r')) l--;
			s.append(buf, l);
			if (end) return true;
		}
		return !s.empty();
	}
};

struct Settings {
	int threads = 1;
	double errorRate = 0.05;
	int edits = -1;
	int strata = 0;
	int64_t maxCandidates = 0;
	int64_t maxReport = 1;
	std::string output = "-";
};

std::string reverseComplement(const std::string& s) {
	std::string r(s.rbegin(), s.rend());
	for (char& c : r) c = baseCode(c) < 0 ? 'N' : "TGCA"[baseCode(c)];
	return r;
}

void appendSam(const ReferenceIndex& idx, const ReadMapper& mapper, const Read& r,
               const Query& q, int64_t maxReport, std::string& out) {
	const std::vector<Hit>& hits = q.hits;
	const std::string qual = r.qual.empty() ? "*" : r.qual;
	if (hits.empty()) {
		out += r.name + "\t4\t*\t0\t0\t*\t*\t0\t0\t" + r.seq + '\t' + qual + '\n';
		return;
	}
	size_t atBest = 0;
	while (atBest < hits.size() && hits[atBest].edits == hits[0].edits) atBest++;
	const int mapq = atBest == 1 ? 60 : atBest == 2 ? 3 : atBest <= 4 ? 1 : 0;
	const size_t count = maxReport ? std::min<size_t>(hits.size(), maxReport) : hits.size();
	for (size_t i = 0; i < count; i++) {
		const Hit& h = hits[i];
		const Segment& seg = idx.segmentAt(h.start);
		out += r.name + '\t' + std::to_string((h.reverse ? 16 : 0) | (i ? 256 : 0)) + '\t';
		out += idx.contigs[seg.contig].name + '\t';
		out += std::to_string(seg.contigStart + h.start - seg.textStart + 1) + '\t';
		out += std::to_string(i ? 0 : mapq) + '\t';
		mapper.cigar(q, h, out);
		out += "\t*\t0\t0\t";
		if (i) out += "*\t*";
		else if (h.reverse) out += reverseComplement(r.seq) + '\t' + std::string(qual.rbegin(), qual.rend());
		else out += r.seq + '\t' + qual;
		out += "\tNM:i:" + std::to_string(h.edits);
		if (!i) out += "\tX0:i:" + std::to_string(atBest);
		out += '\n';
	}
}

int mapReads(const std::string& indexPath, const std::string& readsPath, const Settings& set) {
	auto t0 = Clock::now();
	ReferenceIndex idx;
	idx.load(indexPath);
	std::cerr << "index loaded in " << secondsSince(t0) << " s\n";
	FILE* out = set.output == "-" ? stdout : fopen(set.output.c_str(), "wb");
	if (!out) throw std::runtime_error("cannot write " + set.output);
	std::string header = "@HD\tVN:1.6\tSO:unknown\n";
	for (const Contig& c : idx.contigs)
		header += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.length) + '\n';
	header += "@PG\tID:suremap\tPN:suremap\tVN:2.0\n";
	fwrite(header.data(), 1, header.size(), out);

	t0 = Clock::now();
	ReadFile in(readsPath);
	const size_t BATCH = 1 << 18, CHUNK = 256;
	std::vector<Read> reads(BATCH), incoming(BATCH);
	auto fill = [&in](std::vector<Read>& into) {
		size_t n = 0;
		while (n < into.size() && in.next(into[n])) n++;
		return n;
	};
	std::vector<ReadMapper> mappers(set.threads, ReadMapper(idx));
	uint64_t total = 0;
	std::atomic<uint64_t> mapped(0);
	size_t count = fill(reads);
	while (count) {
		size_t nextCount = 0;
		std::exception_ptr readError;
		std::thread reader([&] {
			try {
				nextCount = fill(incoming);
			} catch (...) {
				readError = std::current_exception();
			}
		});
		std::vector<std::string> sam((count + CHUNK - 1) / CHUNK);
		std::atomic<size_t> nextChunk(0);
		std::vector<std::thread> workers;
		for (int t = 0; t < set.threads; t++)
			workers.emplace_back([&, t] {
				std::vector<Query> queries(ReadMapper::BATCH);
				size_t c;
				while ((c = nextChunk++) < sam.size()) {
					const size_t end = std::min(count, (c + 1) * CHUNK);
					for (size_t i = c * CHUNK; i < end; i += ReadMapper::BATCH) {
						const int m = (int)std::min<size_t>(ReadMapper::BATCH, end - i);
						for (int j = 0; j < m; j++) {
							const std::string& seq = reads[i + j].seq;
							MapOptions opt;
							opt.maxEdits = set.edits >= 0 ? set.edits : (int)(seq.size() * set.errorRate + 1e-9);
							opt.maxEdits = std::min(opt.maxEdits, MAX_EDITS);
							opt.strata = set.strata;
							opt.maxCandidates = set.maxCandidates;
							queries[j].init(seq.data(), (int)seq.size(), opt);
						}
						mappers[t].map(queries.data(), m);
						for (int j = 0; j < m; j++) {
							mapped += !queries[j].hits.empty();
							appendSam(idx, mappers[t], reads[i + j], queries[j], set.maxReport, sam[c]);
						}
					}
				}
			});
		for (std::thread& w : workers) w.join();
		for (const std::string& s : sam)
			if (fwrite(s.data(), 1, s.size(), out) != s.size()) throw std::runtime_error("write failed");
		reader.join();
		if (readError) std::rethrow_exception(readError);
		total += count;
		count = nextCount;
		reads.swap(incoming);
	}
	if (out != stdout && fclose(out)) throw std::runtime_error("write failed");
	MapStats s;
	for (const ReadMapper& m : mappers)
		s.lookups += m.stats.lookups, s.candidates += m.stats.candidates, s.rounds += m.stats.rounds;
	const double sec = secondsSince(t0);
	std::cerr << "mapped " << mapped << " of " << total << " reads in " << sec << " s ("
	          << (total ? sec * 1e6 / total : 0) << " us/read); per read: " << (double)s.lookups / total
	          << " lookups, " << (double)s.candidates / total << " candidates, "
	          << (double)s.rounds / total << " rounds\n";
	return 0;
}

int usage() {
	std::cerr << "usage: suremap index <ref.fa[.gz]> <index>\n"
	             "       suremap map [options] <index> <reads.fq[.gz]>\n\n"
	             "  -t INT    worker threads [1]\n"
	             "  -e FLOAT  maximum edits as a fraction of read length [0.05]\n"
	             "  -v INT    maximum edits per read; overrides -e (at most " << MAX_EDITS << ")\n"
	             "  -x INT    also report hits up to INT edits above the best [0]\n"
	             "  -c INT    heuristic mode: skip searches needing more than INT verifications [0 = lossless]\n"
	             "  -k INT    maximum alignments reported per read [1]\n"
	             "  -a        report every alignment found\n"
	             "  -o FILE   output SAM [stdout]\n";
	return 1;
}

}  // namespace

int main(int argc, char** argv) {
	if (argc < 2) return usage();
	const std::string command = argv[1];
	try {
		if (command == "index" && argc == 4) {
			ReferenceIndex idx;
			idx.build(argv[2], 1);
			idx.save(argv[3]);
			std::cerr << "indexed " << idx.n << " bases in " << idx.contigs.size() << " sequences\n";
			return 0;
		}
		if (command != "map") return usage();
		Settings s;
		int c;
		optind = 2;
		while ((c = getopt(argc, argv, "t:e:v:x:c:k:ao:")) != -1) {
			if (c == 't') s.threads = std::max(1, atoi(optarg));
			else if (c == 'e') s.errorRate = atof(optarg);
			else if (c == 'v') s.edits = atoi(optarg);
			else if (c == 'x') s.strata = std::max(0, atoi(optarg));
			else if (c == 'c') s.maxCandidates = std::max(0, atoi(optarg));
			else if (c == 'k') s.maxReport = std::max(1, atoi(optarg));
			else if (c == 'a') s.maxReport = 0;
			else if (c == 'o') s.output = optarg;
			else return usage();
		}
		if (argc - optind != 2) return usage();
		return mapReads(argv[optind], argv[optind + 1], s);
	} catch (const std::exception& e) {
		std::cerr << "error: " << e.what() << std::endl;
		return 1;
	}
}
