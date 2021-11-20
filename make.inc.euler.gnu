
ifeq ($(PLATFORM), DEBUG)
	OPTS=-g  -O3  -fcheck=all -fbacktrace  -Wall -Wextra -Wpedantic  -Wfatal-errors 	 
	OPTS+= -D trap_errorneous
else
	#OPTS=-g   -O3  -fbacktrace -fstack-arrays -flto   -march=native -mtune=native  
	OPTS=-g   -O3 -ffast-math    -march=native -mtune=native  
	NO_WARN=  -Wno-unused-variable -Wno-tabs -Wno-unused-parameter -Wno-unused-dummy-argument -Wno-unused-function
endif

ifdef USE_PGIEM2G
##############################  SET BY USER
	PGIEM2G_DIR= ../PGIEM2G
	PGIEM2G_LOCAL_MAKE=make.gnu_euler
	PGIEM2G_FFTW3_MPI_LIB= -Wl,-Bstatic -L$(FFTW3_ROOT_DIR)/lib  -lfftw3_mpi -Wl,-Bdynamic
###############################

	USE_MPI=1
	USE_OPENMP=1
	USE_FFTW_OPENMP=1

	PGIEM2G_INC= -I$(PGIEM2G_DIR) -I$(PGIEM2G_DIR)/generated/Vertical
	PGIEM2G_INC+= 	-I$(PGIEM2G_DIR)/generated/Horizontal  -I$(PGIEM2G_DIR)/generated/include
  	PGIEM2G_INC+= -I$(PGIEM2G_DIR)/generated/Templates
	OPTS+=-D MERGE_PGIEM2G
    PGIEM2G_LIB_FILE=$(PGIEM2G_DIR)/libgiem2g.a	
	PGIEM2G_LIB= -L$(PGIEM2G_DIR) -lgiem2g $(PGIEM2G_FFTW3_MPI_LIB)
endif

ifndef NO_HDF5
	USE_MPI:=1
endif

ifndef USE_MPI
	FC=gfortran
else
	FC=mpifort
	OPTS+=-D USE_MPI
	OPTS+=-D LEGACY_MPI=1
endif

ifdef USE_OPENMP
	OPTS+= -D USE_OPENMP 
	OPTS+= -fopenmp
else
	#OPTS+= -fopenmp
endif

TRAPS= -ffpe-trap=zero,underflow,overflow,denormal,invalid -finit-real=snan -finit-derived

FFTW_INC=$(FFTW3_ROOT_DIR)/include/
LIB_BLAS=$(GOTOBLAS2)/lib/ -lopenblas


ifdef USE_FFTW_OPENMP
	LIB_FFTW=$(FFTW3_ROOT_DIR)/lib  -lfftw3_omp  -lfftw3 
	OPTS+= -D USE_FFTW_OPENMP
else
	LIB_FFTW=$(FFTW3_ROOT_DIR)/lib    -lfftw3 
endif

LIBS+= -L$(LIB_BLAS)
LIBS+=  -L$(LIB_FFTW)

HDF5_LIBS =-L$(HDF5ROOT)/lib  -lhdf5hl_fortran -lhdf5_hl -lhdf5_fortran -lhdf5
HDF5_INCS=-I$(HDF5ROOT)/include

DYN_LIBS=-lz -lsz -ldl


INCLUDE=  -I$(FFTW_INC)
