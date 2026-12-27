#include "index.h"

#include <zlib.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#include "../../third_party/libsais/libsais.h"
#include "../../third_party/libsais/libsais64.h"

namespace {

const char MAGIC[8] = {'S', 'U', 'R', 'E', 'I', 'D', 'X', '2'};

struct File {
	FILE* f;
	File(const std::string& path, const char* mode) : f(fopen(path.c_str(), mode)) {
		if (!f) throw std::runtime_error("cannot open " + path);
	}
	~File() { if (f) fclose(f); }
	void write(const void* p, size_t bytes) {
		if (fwrite(p, 1, bytes, f) != bytes) throw std::runtime_error("index write failed");
	}
	void read(void* p, size_t bytes) {
		if (fread(p, 1, bytes, f) != bytes) throw std::runtime_error("truncated index");
	}
	void close() {
		FILE* tmp = f;
		f = nullptr;
		if (fclose(tmp)) throw std::runtime_error("index write failed");
	}
	template <class T> void put(const T& v) { write(&v, sizeof(T)); }
	template <class T> T get() { T v; read(&v, sizeof(T)); return v; }
	template <class T> void putVec(const std::vector<T>& v) {
		put<uint64_t>(v.size());
		write(v.data(), v.size() * sizeof(T));
	}
	template <class T> void getVec(std::vector<T>& v) {
		v.resize(get<uint64_t>());
		read(v.data(), v.size() * sizeof(T));
	}
};

}  // namespace

void ReferenceIndex::build(const std::string& fasta, int threads) {
	std::vector<uint8_t> codes;
	gzFile in = gzopen(fasta.c_str(), "rb");
	if (!in) throw std::runtime_error("cannot open " + fasta);
	std::vector<char> buf(1 << 20);
	bool inHeader = false, nameDone = false, inSegment = false;
	int got;
	while ((got = gzread(in, buf.data(), buf.size())) > 0) {
		for (int i = 0; i < got; i++) {
			const char c = buf[i];
			if (inHeader) {
				if (c == '\n') inHeader = false;
				else if (c == ' ' || c == '\t' || c == '\r') nameDone = true;
				else if (!nameDone) contigs.back().name += c;
			} else if (c == '>') {
				contigs.push_back(Contig{"", 0});
				inHeader = true, nameDone = false, inSegment = false;
			} else if (c != '\n' && c != '\r' && !contigs.empty()) {
				const int code = baseCode(c);
				if (code < 0) {
					inSegment = false;
				} else {
					if (!inSegment)
						segments.push_back(Segment{codes.size(), 0, (uint32_t)contigs.size() - 1,
						                           contigs.back().length});
					inSegment = true;
					codes.push_back(code);
					segments.back().length++;
				}
				contigs.back().length++;
			}
		}
	}
	gzclose(in);
	if (got < 0) throw std::runtime_error("corrupt input " + fasta);

	n = codes.size();
	if (n < 32) throw std::runtime_error("reference is too short");
	if (n >= (int64_t)UINT32_MAX) throw std::runtime_error("reference exceeds 2^32 bases");
	text.reset(n);
	for (int64_t i = 0; i < n; i++) text.set(i, codes[i]);

	if (n < INT32_MAX) {
		sa.resize(n);
		if (libsais(codes.data(), (int32_t*)sa.data(), (int32_t)n, 0, nullptr))
			throw std::runtime_error("suffix array construction failed");
	} else {
		std::vector<int64_t> wide(n);
		if (libsais64(codes.data(), wide.data(), n, 0, nullptr))
			throw std::runtime_error("suffix array construction failed");
		sa.assign(wide.begin(), wide.end());
	}

	k = 8;
	while (k < 14 && (1LL << (2 * (k + 1))) <= n) k++;
	table.assign((1ULL << (2 * k)) + 1, 0);
	const PackedView t = text.view();
	for (int64_t i = 0; i < n; i++) table[(t.load(i) >> (64 - 2 * k)) + 1]++;
	for (size_t i = 1; i < table.size(); i++) table[i] += table[i - 1];
}

void ReferenceIndex::save(const std::string& path) const {
	File f(path, "wb");
	f.write(MAGIC, sizeof(MAGIC));
	f.put<int64_t>(n);
	f.put<int32_t>(k);
	f.put<uint64_t>(contigs.size());
	for (const Contig& c : contigs) {
		f.put<uint64_t>(c.name.size());
		f.write(c.name.data(), c.name.size());
		f.put<uint64_t>(c.length);
	}
	f.putVec(segments);
	f.putVec(text.words);
	f.putVec(sa);
	f.putVec(table);
	f.close();
}

void ReferenceIndex::load(const std::string& path) {
	File f(path, "rb");
	char magic[8];
	f.read(magic, sizeof(magic));
	if (memcmp(magic, MAGIC, sizeof(magic))) throw std::runtime_error(path + " is not a SureMap index");
	n = f.get<int64_t>();
	k = f.get<int32_t>();
	contigs.resize(f.get<uint64_t>());
	for (Contig& c : contigs) {
		c.name.resize(f.get<uint64_t>());
		f.read(&c.name[0], c.name.size());
		c.length = f.get<uint64_t>();
	}
	f.getVec(segments);
	f.getVec(text.words);
	text.length = n;
	f.getVec(sa);
	f.getVec(table);
}

const Segment& ReferenceIndex::segmentAt(uint64_t textPos) const {
	auto it = std::upper_bound(segments.begin(), segments.end(), textPos,
	                           [](uint64_t p, const Segment& s) { return p < s.textStart; });
	return *(it - 1);
}
