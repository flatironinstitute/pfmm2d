# Top-level makefile for pfmm2d
#
# Builds libpfmm2d.a from src/, links it against the fmm2d and finufft
# submodules under deps/. Override compilers / FFTW paths in make.inc.
#
# Common targets:
#   make deps      build the fmm2d and finufft submodules
#   make           build libpfmm2d.a (default)
#   make test      build the four periodicity-test drivers
#   make bench     build the bench100k single-thread Laplace timing driver
#   make examples  build the figure1/2/3 paper-reproducibility drivers
#   make runtest   build and run all four test drivers (single-threaded)
#   make runbench  build and run bench100k (single-threaded)
#   make clean     remove pfmm2d build artifacts (leaves submodules alone)
#   make cleandeps clean the submodule build trees

# ---------- compilers ----------
FC      ?= gfortran
CC      ?= gcc
FFLAGS  ?= -fPIC -O3 -funroll-loops -march=native -std=legacy -w
CFLAGS  ?= -fPIC -O3

# ---------- paths ----------
SRC_DIR   := src
TEST_DIR  := test
EX_DIR    := examples
BUILD     := build
LIBSTATIC := lib-static

FINUFFT_DIR := deps/finufft
FMM2D_DIR   := deps/fmm2d

FINUFFT_INC := $(FINUFFT_DIR)/include
FINUFFT_LIB := $(FINUFFT_DIR)/lib/libfinufft.so
FMM2D_LIB   := $(FMM2D_DIR)/lib-static/libfmm2d.a

# ---------- FFTW and system libs ----------
FFTWNAME      ?= fftw3
FFTWOMPSUFFIX ?= omp
LIBSFFT       ?= -l$(FFTWNAME) -l$(FFTWNAME)_$(FFTWOMPSUFFIX) \
                 -l$(FFTWNAME)f -l$(FFTWNAME)f_$(FFTWOMPSUFFIX) -lm -lgomp

# user-local overrides
-include make.inc

# ---------- pfmm2d sources ----------
F_SRCS  := $(wildcard $(SRC_DIR)/*.f)
F90_SRCS:= $(wildcard $(SRC_DIR)/*.f90)
C_SRCS  := $(wildcard $(SRC_DIR)/*.c)
F_OBJS  := $(patsubst $(SRC_DIR)/%.f,$(BUILD)/%.o,$(F_SRCS))
F90_OBJS:= $(patsubst $(SRC_DIR)/%.f90,$(BUILD)/%.o,$(F90_SRCS))
C_OBJS  := $(patsubst $(SRC_DIR)/%.c,$(BUILD)/%.o,$(C_SRCS))
OBJS    := $(F_OBJS) $(F90_OBJS) $(C_OBJS)

LIB := $(LIBSTATIC)/libpfmm2d.a

# ---------- top-level phony targets ----------
.PHONY: all deps lib test bench examples runtest runbench clean cleandeps

all: lib

# ---------- submodule build ----------
deps: $(FMM2D_LIB) $(FINUFFT_LIB)

$(FMM2D_LIB):
	$(MAKE) -C $(FMM2D_DIR) lib

$(FINUFFT_LIB):
	$(MAKE) -C $(FINUFFT_DIR) lib

# ---------- pfmm2d static library ----------
lib: $(LIB)

$(BUILD):
	mkdir -p $(BUILD)

$(LIBSTATIC):
	mkdir -p $(LIBSTATIC)

$(BUILD)/%.o: $(SRC_DIR)/%.f | $(BUILD)
	$(FC) -c $(FFLAGS) $< -o $@

$(BUILD)/%.o: $(SRC_DIR)/%.f90 | $(BUILD)
	$(FC) -c $(FFLAGS) $< -o $@

$(BUILD)/%.o: $(SRC_DIR)/%.c | $(BUILD)
	$(CC) -c $(CFLAGS) -I$(FINUFFT_INC) $< -o $@

$(LIB): $(OBJS) | $(LIBSTATIC)
	ar rcs $@ $(OBJS)

# ---------- test drivers ----------
TEST_DRIVERS := bench100k testalllpfmm2d testallypfmm2d testallspfmm2d testmspfmm2d
TEST_AUX_OBJ := $(TEST_DIR)/hkrand.o $(TEST_DIR)/dlaran.o
TEST_BINS    := $(addprefix $(TEST_DIR)/,$(TEST_DRIVERS))

test: $(TEST_BINS)
bench: $(TEST_DIR)/bench100k

$(TEST_DIR)/%.o: $(TEST_DIR)/%.f
	$(FC) -c $(FFLAGS) $< -o $@

$(TEST_DIR)/%: $(TEST_DIR)/%.o $(TEST_AUX_OBJ) $(LIB) | deps
	$(FC) $< $(TEST_AUX_OBJ) -o $@ \
	      $(LIB) -L$(FMM2D_DIR)/lib-static -lfmm2d \
	      $(FINUFFT_LIB) $(LIBSFFT)

# ---------- example drivers (figure1/2/3) ----------
EX_DRIVERS := figure1 figure2 figure3
EX_BINS    := $(addprefix $(EX_DIR)/,$(EX_DRIVERS))

examples: $(EX_BINS)

$(EX_DIR)/%.o: $(EX_DIR)/%.f
	$(FC) -c $(FFLAGS) $< -o $@

$(EX_DIR)/%: $(EX_DIR)/%.o $(TEST_AUX_OBJ) $(LIB) | deps
	$(FC) $< $(TEST_AUX_OBJ) -o $@ \
	      $(LIB) -L$(FMM2D_DIR)/lib-static -lfmm2d \
	      $(FINUFFT_LIB) $(LIBSFFT)

# ---------- run targets ----------
runtest: test
	@for t in $(TEST_BINS); do \
	    echo "=== $$t ==="; \
	    OMP_NUM_THREADS=1 $$t || exit 1; \
	done

runbench: bench
	ulimit -s unlimited && OMP_NUM_THREADS=1 $(TEST_DIR)/bench100k

# ---------- clean ----------
clean:
	rm -rf $(BUILD) $(LIBSTATIC)
	rm -f $(TEST_DIR)/*.o $(TEST_BINS)
	rm -f $(EX_DIR)/*.o $(EX_BINS)

cleandeps:
	-$(MAKE) -C $(FMM2D_DIR) clean
	-$(MAKE) -C $(FINUFFT_DIR) clean
