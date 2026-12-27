SHELL = /bin/sh
CXX ?= g++
CXXFLAGS ?= -O3 -march=native -funroll-loops
CPPFLAGS = -I. -Isrc -std=c++11 -DNDEBUG -pthread -Wall -Wextra -Wno-unused-parameter

ALIGNER  = SureMap-Aligner.o
INDEXER  = SureMap-Indexer.o

ALIGNER_SRC = \
	src/aligner_main.cpp \
	src/align/globals.cpp \
	src/align/dna.cpp \
	src/align/fm_search.cpp \
	src/align/pairwise_align.cpp \
	src/align/search.cpp \
	src/align/cigar.cpp \
	src/align/sam_output.cpp \
	src/align/mapper_short.cpp \
	src/align/mapper_hard.cpp \
	src/align/mapper_long.cpp \
	src/align/options.cpp \
	src/align/runner.cpp

INDEXER_SRC = src/indexer_main.cpp psascan_src/utils.cpp
INDEXER_LIBS = -ldivsufsort -ldivsufsort64 -fopenmp

all: aligner indexer suremap

aligner: $(ALIGNER)

indexer: $(INDEXER)

$(ALIGNER): $(ALIGNER_SRC)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -o $@ $(ALIGNER_SRC)

$(INDEXER): $(INDEXER_SRC)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -fopenmp -o $@ $(INDEXER_SRC) $(INDEXER_LIBS)

SUREMAP_SRC = src/exact/main.cpp src/exact/mapper.cpp src/exact/index.cpp
SAIS_OBJ = third_party/libsais/libsais.o third_party/libsais/libsais64.o

third_party/libsais/%.o: third_party/libsais/%.c
	$(CC) -O3 -c -o $@ $<

suremap: $(SUREMAP_SRC) $(wildcard src/exact/*.h) $(SAIS_OBJ)
	$(CXX) -std=c++14 -pthread -Wall -Wextra -Wno-unused-parameter $(CXXFLAGS) -o $@ $(SUREMAP_SRC) $(SAIS_OBJ) -lz

test: $(ALIGNER) suremap
	./tests/run_tests.sh ./$(ALIGNER)
	python3 tests/exact_brute_force.py ./suremap tests/work

clean:
	/bin/rm -f $(ALIGNER) $(INDEXER) suremap $(SAIS_OBJ)
	/bin/rm -rf tests/work

.PHONY: all aligner indexer test clean
