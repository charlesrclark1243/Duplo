# Builds parent_ani (all-pairs founder ANI) against the vendored edlib in Duplo/cpp/vendor.
# Dependencies: g++ with OpenMP.

CXX := g++
# Portable AVX2 baseline, not -march=native: on a cluster the binary is often built on a login
# node and run on a compute node with a different CPU, where native code can die with SIGILL.
# Override for a single-machine build:  make ARCH=-march=native
ARCH ?= -march=x86-64-v3
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -fopenmp $(ARCH)

EDLIB_DIR := ../../../cpp/vendor

.PHONY: all clean

all: parent_ani

parent_ani: parent_ani.cpp $(EDLIB_DIR)/edlib.cpp $(EDLIB_DIR)/edlib.h
	$(CXX) $(CXXFLAGS) -I$(EDLIB_DIR) parent_ani.cpp $(EDLIB_DIR)/edlib.cpp -o $@

clean:
	rm -f parent_ani
