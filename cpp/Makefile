# Duplo C++ Implementation Makefile
# Dependencies:
#   - zlib (via conda or system: apt install zlib1g-dev)
#   - edlib (vendored in vendor/)
#   - OpenMP (usually included with GCC)

# The duplo conda environment provides the compiler and exports CXX on activation; without it,
# the system g++ is used.
CXX ?= g++
# Portable by default, so binaries built on one node also run on older CPUs of a cluster.
# `make ARCH=native` builds for the build machine's CPU, as the paper's binaries were.
ARCH ?= x86-64-v2
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -fopenmp -march=$(ARCH)

# Conda environment paths (adjust CONDA_PREFIX if needed)
CONDA_PREFIX ?= $(HOME)/miniconda3/envs/duplo
CONDA_INC := $(CONDA_PREFIX)/include
CONDA_LIB := $(CONDA_PREFIX)/lib

# Directories
SRC_DIR := src
INC_DIR := include
BIN_DIR := bin
OBJ_DIR := obj
VENDOR_DIR := vendor
# dashing2, the sketch prefilter of similarity clustering: the git submodule vendor/dashing2, the
# Duplo fork of dashing2 2.1.20 (tag v2.1.20-duplo.2) with the two upstream fixes for matrix rows
# that 2.1.20 can silently drop (dnbaker/dashing2 0dd3a4e and 6ef538c). Built here with the same
# -march as Duplo and installed as bin/dashing2, which the workflow calls instead of any dashing2
# on PATH. After cloning: git submodule update --init --recursive
DASHING2_DIR := $(VENDOR_DIR)/dashing2

# Include paths
INCLUDES := -I$(INC_DIR) -I$(VENDOR_DIR) -I$(CONDA_INC)

# Library paths and flags
LDFLAGS := -L$(CONDA_LIB) -lz -lpthread -Wl,-rpath,$(CONDA_LIB)

# libleidenalg (the C++ lib Python leidenalg wraps) + igraph — only similarity_cluster needs
# them. They live in the active conda env, so default to CONDA_PREFIX (which conda exports on
# `activate`) rather than a machine-specific path. Override with `make IGRAPH_PREFIX=...` if
# igraph is installed elsewhere.
IGRAPH_PREFIX ?= $(CONDA_PREFIX)
IGRAPH_INC := -I$(IGRAPH_PREFIX)/include -I$(IGRAPH_PREFIX)/include/igraph
IGRAPH_LIB := -L$(IGRAPH_PREFIX)/lib -llibleidenalg -ligraph -Wl,-rpath,$(IGRAPH_PREFIX)/lib

# Common sources and objects
COMMON_SRCS := $(wildcard $(SRC_DIR)/common/*.cpp)
COMMON_OBJS := $(patsubst $(SRC_DIR)/%.cpp,$(OBJ_DIR)/%.o,$(COMMON_SRCS))

# Vendored edlib
EDLIB_OBJ := $(OBJ_DIR)/vendor/edlib.o

# All targets
TARGETS := duplo_trim duplo_extract_metadata duplo_length_cluster \
           duplo_similarity_cluster duplo_split_bins \
           duplo_select_representatives duplo_collect_merge_input \
           duplo_assemble_final_clusters duplo_check_convergence \
           duplo_extract_consensus_inputs duplo_build_consensus \
           duplo_list_json_ids

.PHONY: all clean dirs check-deps dashing2

all: dirs check-deps $(TARGETS) dashing2

dirs:
	@mkdir -p $(BIN_DIR) $(OBJ_DIR)/common $(OBJ_DIR)/vendor

check-deps:
	@if [ ! -f "$(CONDA_INC)/zlib.h" ]; then \
		echo "Error: zlib.h not found at $(CONDA_INC)/zlib.h"; \
		echo "Please activate conda environment: conda activate duplo"; \
		echo "Or install zlib: apt install zlib1g-dev"; \
		exit 1; \
	fi
	@if [ ! -f "$(DASHING2_DIR)/Makefile" ] || [ ! -f "$(DASHING2_DIR)/bonsai/hll/include/sketch/hash.h" ]; then \
		echo "Error: the dashing2 submodule ($(DASHING2_DIR)) is missing or incomplete."; \
		echo "Run: git submodule update --init --recursive"; \
		exit 1; \
	fi

# Vendored edlib
$(OBJ_DIR)/vendor/edlib.o: $(VENDOR_DIR)/edlib.cpp $(VENDOR_DIR)/edlib.h
	$(CXX) $(CXXFLAGS) -I$(VENDOR_DIR) -c $< -o $@

# Common object files
$(OBJ_DIR)/common/%.o: $(SRC_DIR)/common/%.cpp $(INC_DIR)/common/*.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# Tool targets (simpler ones don't need edlib)
duplo_trim: $(SRC_DIR)/trim.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_extract_metadata: $(SRC_DIR)/extract_metadata.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_length_cluster: $(SRC_DIR)/length_cluster.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_extract_consensus_inputs: $(SRC_DIR)/extract_consensus_inputs.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_build_consensus: $(SRC_DIR)/build_consensus.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

# Similarity cluster needs edlib
duplo_similarity_cluster: $(SRC_DIR)/similarity_cluster.cpp $(COMMON_OBJS) $(EDLIB_OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(IGRAPH_INC) $^ -o $(BIN_DIR)/$@ $(LDFLAGS) $(IGRAPH_LIB)

duplo_split_bins: $(SRC_DIR)/split_bins.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_list_json_ids: $(SRC_DIR)/list_json_ids.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_select_representatives: $(SRC_DIR)/select_representatives.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_collect_merge_input: $(SRC_DIR)/collect_merge_input.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_assemble_final_clusters: $(SRC_DIR)/assemble_final_clusters.cpp $(COMMON_OBJS) $(EDLIB_OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

duplo_check_convergence: $(SRC_DIR)/check_convergence.cpp $(COMMON_OBJS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $(BIN_DIR)/$@ $(LDFLAGS)

# dashing2 from the submodule. Its own Makefile is used unchanged; only the CPU target, compiler and
# zlib location are passed in. (libBigWig's build edits libBigWig/Makefile in place, so the submodule
# shows as modified after a build; `make clean` restores it.)
dashing2: dirs
	CPATH="$(CONDA_INC)$${CPATH:+:$$CPATH}" LIBRARY_PATH="$(CONDA_LIB)$${LIBRARY_PATH:+:$$LIBRARY_PATH}" \
	$(MAKE) -C $(DASHING2_DIR) dashing2 CXX="$(CXX)" TARGET_FLAG=-march=$(ARCH) \
		LIB="-L$(CONDA_LIB) -lz -Wl,-rpath,$(CONDA_LIB)"
	cp $(DASHING2_DIR)/dashing2 $(BIN_DIR)/dashing2

clean:
	rm -rf $(BIN_DIR)/* $(OBJ_DIR)/*
	-$(MAKE) -C $(DASHING2_DIR) clean
	-$(MAKE) -C $(DASHING2_DIR)/libBigWig clean
	-git -C $(DASHING2_DIR)/libBigWig checkout -- Makefile 2>/dev/null

# Debug build
debug: CXXFLAGS := -std=c++17 -g -O0 -Wall -Wextra -fopenmp -DDEBUG
debug: clean all

# Print variables for debugging Makefile
print-%:
	@echo $* = $($*)

# Help target
help:
	@echo "Duplo C++ Build System"
	@echo ""
	@echo "Targets:"
	@echo "  all                    - Build all tools (default)"
	@echo "  clean                  - Remove build artifacts"
	@echo "  debug                  - Build with debug symbols"
	@echo ""
	@echo "Individual tools:"
	@echo "  duplo_trim             - Barcode trimming"
	@echo "  duplo_extract_metadata - Extract read metadata"
	@echo "  duplo_length_cluster   - Length-based clustering"
	@echo "  duplo_similarity_cluster - Similarity clustering (main)"
	@echo "  duplo_split_bins       - Split oversized length bins"
	@echo "  duplo_select_representatives - Quality-based rep selection"
	@echo "  duplo_collect_merge_input    - Prepare merge inputs"
	@echo "  duplo_assemble_final_clusters - Assemble final clusters"
	@echo "  duplo_check_convergence      - Check merge convergence"
	@echo "  duplo_extract_consensus_inputs - Extract per-cluster consensus inputs"
	@echo "  duplo_build_consensus        - Build consensus FASTQ from spoa alignments"
	@echo "  duplo_list_json_ids          - Print bin ids from a pipeline JSON (for the shell scripts)"
	@echo "  dashing2                     - Build the dashing2 fork from the vendor/dashing2 submodule"
	@echo ""
	@echo "Dependencies:"
	@echo "  - zlib (via conda env or apt install zlib1g-dev)"
	@echo "  - edlib (vendored in vendor/)"
	@echo "  - igraph + libleidenalg (duplo_similarity_cluster only)"
	@echo "  - dashing2 (git submodule vendor/dashing2, built by make)"
	@echo "  - spoa, GNU parallel (external CLIs, installed via conda)"
	@echo ""
	@echo "Usage:"
	@echo "  conda activate duplo"
	@echo "  make"
