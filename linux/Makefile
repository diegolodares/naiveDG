#
# naiveDG makefile. Usage:
#
#   * make [-j<N>] --> build the program (parallel build, use <N> threads)
#   * make clean   --> clean folders
#   * make run     --> run program
#


#
# Generalities
#

CXX:=${CXX} -std=c++2a
SHARED_LIBS=-lstdc++fs

# configuration: can be Debug, Release or Release_noMPI
CONF=Release

# executable name and entry point
EXEC=naiveDG
ENTRY_POINT_SRC=main.cpp

# equation system for the case launcher (see case_launcher.cpp)
EQSYSTEM=RANSSAneg

# MPI library compilation opts:
# grep -c ^processor /proc/cpuinfo
# grep ^cpu\\scores /proc/cpuinfo | uniq |  awk '{print $4}' 
# NOTE: OpenMPI has a bad integration in Multivac, you should use Intel-MPI
# (the default one)
OPENMPI=false


# the solver has to do more things if we want to do an entropy stability analysis
ENTROPY_STABILITY_ANALYSIS=false


#
# Variables for the "make run" target
#

RUN_ARGS=
MPI_NP=4
OMP_NT=36

# guided, dynamic, static, for "make run" --> guided is the best one
OMP_SCHED=guided


#
# Build setup
#

# my utility header-only library
TR7_ROOT=../tr7

# METIS library: performs mesh partitioning
METIS_INCLUDE_DIR=../metis-5.1.0/gcc/include
METIS_LIB_DIR=../metis-5.1.0/gcc/lib
METIS_LIB=libmetis.a

# PETSc library: sparse matrix linear solver
ifeq ($(CONF), Release)
    PETSC_CONF=gcc_flto
    #PETSC_CONF=gcc_stubs
else ifeq ($(CONF), Release_noMPI)
    #PETSC_CONF=gcc_flto_sequential
    PETSC_CONF=gcc_stubs
else ifeq ($(CONF), Debug)
    PETSC_CONF=gcc_sequential
else
    $(error invalid CONF for naiveDG)
endif
PETSC_INCLUDE_DIR=../petsc-3.13.3/$(PETSC_CONF)/include
PETSC_LIB_DIR=../petsc-3.13.3/$(PETSC_CONF)/lib
PETSC_LIB=libpetsc.a libf2clapack.a libf2cblas.a
SHARED_LIBS+=-ldl

# default defines
DEFINES= -D_$(EQSYSTEM) -DVIB

ifeq ($(ENTROPY_STABILITY_ANALYSIS), true)
    DEFINES+=-DENTROPY_STABILITY_ANALYSIS
endif


# compilation folders
SRCDIR=../src
BINDIR=./bin/$(CONF)
BUILDDIR=./build/$(CONF)
DEPSDIR=./deps/$(CONF)

$(shell mkdir -p $(BINDIR) >/dev/null)
$(shell mkdir -p $(BUILDDIR) >/dev/null)
$(shell mkdir -p $(DEPSDIR) >/dev/null)

# includes
INCLUDE=$(addprefix -iquote, $(TR7_ROOT) $(METIS_INCLUDE_DIR) $(SRCDIR)) $(addprefix -I, $(PETSC_INCLUDE_DIR))

# library dependencies
LIBS= $(addprefix $(METIS_LIB_DIR)/, $(METIS_LIB)) $(addprefix $(PETSC_LIB_DIR)/, $(PETSC_LIB)) $(SHARED_LIBS)

# compilation files
EXEC:=$(BINDIR)/$(EXEC)

SRCS=$(wildcard $(SRCDIR)/*.cpp $(SRCDIR)/*/*.cpp)
SRCS:=$(filter-out $(SRCDIR)/$(notdir $(ENTRY_POINT_SRC)), $(SRCS))

OBJS=$(addprefix $(BUILDDIR)/, $(filter-out case_launcher.o ib_external.o, $(notdir $(SRCS:.cpp=.o))))
ENTRY_POINT_OBJ= $(addprefix $(BUILDDIR)/, $(notdir $(ENTRY_POINT_SRC:.cpp=.o)))


# compilation & link flags: -flto is god!!
ifeq ($(CONF), Debug)
    FLAGS+=-O0 -g -Wall -Wextra -Wpedantic

    ifeq ($(GPROF), true)
        FLAGS+=-pg
    endif

else
    RELEASE_FLAGS=true
    DEFINES+= -DNDEBUG

    ifeq ($(CONF), Release)
        MPI:=true
    else ifeq ($(CONF), Release_noMPI)
        MPI:=false
    endif

endif

# optimization flags
ifeq ($(RELEASE_FLAGS), true)
    # gcc is our best compiler, yields the fastest code
    FLAGS+=-Ofast -fno-fast-math -flto -Wall -Wextra -Wpedantic -fmax-errors=3 -fno-math-errno -fno-signaling-nans -fno-trapping-math
    #-fopt-info-vec-optimized to see which loops have been vectorized
    #-msse2
    #-mtune=native
    #-march=native
    #-Ofast instead of -O3, enables fast math
    
    # flags for icpc.... much worse compiler
    #FLAGS+= -O3 -ip -ipo -xHost -Wall -diag-error-limit=3
    #-ffat-lto-objects for compatibility with gcc's -flto
endif

# OpenMP flag to be used in compilation & link
FLAGS+=-fopenmp

# MPI: can be set to true, false or stub (for dummy-MPI tests & debugging)
ifeq ($(MPI), false)
    RUN=$(EXEC) $(RUN_ARGS)

else ifeq ($(MPI), stub)
    DEFINES+=-D_MPI -D_MPI_STUB
    RUN=$(EXEC) $(RUN_ARGS)

else ifeq ($(MPI), true)
    DEFINES+=-D_MPI
    
    ifeq ($(OPENMPI), true)
        # OpenMPI 3.1.3 (do not use it in Multivac, bad times...)
        # the following lines are equivalent to calling bash function "$ ompi313" in multivac
        export OMPI_CXX:=$(CXX)
        export MPI_ROOT=/home/locus/gen/openmpi/openmpi-3.1.3
        export PATH:=/home/locus/gen/openmpi/openmpi-3.1.3/bin:/opt_cluster/gcc/gcc-8.2.0/bin:${PATH}
        export LD_LIBRARY_PATH:=/home/locus/gen/openmpi/openmpi-3.1.3/lib:/opt_cluster/gcc/gcc-8.2.0/lib64:${LD_LIBRARY_PATH}
        export LIBRARY_PATH:=/home/locus/gen/openmpi/openmpi-3.1.3/lib:/opt_cluster/gcc/gcc-8.2.0/lib64:${LIBRARY_PATH}

        CXX:=mpicxx

    else
        # Intel MPI (our default)
        export I_MPI_FABRICS=shm:ofa
        export I_MPI_PIN_DOMAIN=socket
        #export I_MPI_PIN_DOMAIN=auto
        CXX:=mpicxx -cxx=$(CXX)

    endif

    RUN=mpiexec -np $(MPI_NP) $(EXEC) $(RUN_ARGS)

endif

# dependencies
DEPFLAGS= -MT $@ -MMD -MP -MF $(DEPSDIR)/$(notdir $(basename $@)).Td
DEPPOSTCOMPILE= @mv -f $(DEPSDIR)/$(notdir $(basename $@)).Td $(DEPSDIR)/$(notdir $(basename $@)).d && touch $@ 

#
# Build recipes
#

.DEFAULT_GOAL:=all
space:=
space+=
VPATH:=$(subst $(space),:,$(shell find $(SRCDIR) -type d))

$(BUILDDIR)/%.o: %.cpp $(DEPSDIR)/%.d
	$(CXX) $(FLAGS) $(DEPFLAGS) $(INCLUDE) $(DEFINES) -c $< -o $@
	$(DEPPOSTCOMPILE)

$(EXEC): $(OBJS) $(ENTRY_POINT_OBJ)
	$(CXX) $(FLAGS) -o $(EXEC) $(ENTRY_POINT_OBJ) $(OBJS) $(LIBS)

.PHONY: all
all: $(EXEC)

.PHONY: clean
clean:
	rm -rf $(BUILDDIR)
	rm -rf $(DEPSDIR)
	rm -rf $(BINDIR)

.PHONY: distclean
distclean:
	rm -rf ./bin
	rm -rf ./deps
	rm -rf ./build

$(DEPSDIR)/%.d: ;
.PRECIOUS: $(DEPSDIR)/%.d
-include $(wildcard $(patsubst %, $(DEPSDIR)/%.d, $(notdir $(basename $(SRCS))) $(notdir $(basename $(ENTRY_POINT_SRC)))))


#
# Some extra handy recipes
#

.PHONY: run
run: all
	export OMP_SCHEDULE=$(OMP_SCHED) && \
	export OMP_NUM_THREADS=$(OMP_NT) && \
	$(RUN)

.PHONY: nohup
nohup: all
	export OMP_SCHEDULE=$(OMP_SCHED) && \
	export OMP_NUM_THREADS=$(OMP_NT) && \
	nohup $(RUN) & disown

.PHONY:assembly
assembly: $(SRCDIR)/$(ENTRY_POINT_SRC)
	$(CXX) -S -fverbose-asm -g -O2 $(INCLUDE) $(DEFINES) -c $< -o $@.s $(OMP_COMPILE)
	as -alhnd $@.s > $@.lst
	rm -f $@.s a.out

.PHONY: perf
perf: all
	export OMP_SCHEDULE=$(OMP_SCHED) && \
	export OMP_NUM_THREADS=$(OMP_NT) && \
	perf stat -d $(EXEC)
