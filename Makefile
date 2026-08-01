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

all: aligner indexer

aligner: $(ALIGNER)

indexer: $(INDEXER)

$(ALIGNER): $(ALIGNER_SRC)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -o $@ $(ALIGNER_SRC)

$(INDEXER): $(INDEXER_SRC)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -fopenmp -o $@ $(INDEXER_SRC) $(INDEXER_LIBS)

test: $(ALIGNER)
	./tests/run_tests.sh ./$(ALIGNER)

clean:
	/bin/rm -f $(ALIGNER) $(INDEXER)
	/bin/rm -rf tests/work

.PHONY: all aligner indexer test clean
