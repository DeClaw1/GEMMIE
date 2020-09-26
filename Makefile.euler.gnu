
ifndef PLATFORM
	PLATFORM=DEBUG
endif


ifeq ($(PLATFORM), DEBUG)
	OPTS=-g -O3 -fcheck=all  -Wall -Wextra -Wpedantic  -Wfatal-errors 	
else
	OPTS=-g   -O3  -fbacktrace -fstack-arrays -flto   -march=native -mtune=native  
	NO_WARN=  -Wno-unused-variable -Wno-tabs -Wno-unused-parameter -Wno-unused-dummy-argument -Wno-unused-function
endif


ifndef USE_MPI
	FC=gfortran
else
	FC=mpifort
	OPTS+=-D USE_MPI
	OPTS+=-D LEGACY_MPI=1
endif

TRAPS= -ffpe-trap=zero,underflow,overflow,denormal,invalid

FFTW_INC=$(FFTW3_ROOT_DIR)/include/
LIB_FFTW=$(FFTW3_ROOT_DIR)/lib64    -lfftw3 
LIB_BLAS=$(GOTOBLAS2)/lib/ -lopenblas

LIBS+= -L$(LIB_BLAS)
LIBS+=  -L$(LIB_FFTW)
INCLUDE= -I.  -I$(FFTW_INC)

####################################################################################
OPTS+= $(NO_WARN)
OPTS+=$(USER_OPTIONS)
ifdef use_traps
	OPTS+=$(TRAPS)
endif
OPTS+= -D trap_errorneous

INCLUDE+= -I. -I./General_Utilities


ifneq ($(use-git-files), no)

#SRC:=$(shell git ls-files |grep -E "\w+\.for|\.FOR|\.f90|\.F90"|grep -v "include" )
SRC:=$(shell git ls-files |grep -E "\w+\.for|\.FOR|\.f90|\.F90" )

else

$(warning "All fortran source files from current directory and subdirectories  will be used in building dependencies")

endif

MAIN_PROG=./gemmie.F90

DEPS=auto_deps

fobjs:=$(shell ./mk_fortan_deps.pl -r  -f $(SRC) --include-paths $(INCLUDE)  -t $(MAIN_PROG) -o $(DEPS) )

ifeq ($(fobjs), ) 

$(error "Error in the autogeneration of the dependences")
else

endif

VALIDATE_INPUT=./Utilities/validate_input.F90
VAL_DEPS=val_deps

validate_objs:=$(shell ./mk_fortan_deps.pl -r  -f $(SRC) --include-paths $(INCLUDE)  -t $(VALIDATE_INPUT) -o $(VAL_DEPS) )

all: gemmie validate

gemmie: $(fobjs)
	$(FC) $(OPTS)   $(fobjs)  -o gemmie  $(LIBS)
	echo "DONE!!"

validate: $(validate_objs)
	$(FC) $(OPTS)   $(validate_objs)  -o validate_gemmie_input  $(LIBS)
	echo "DONE!!"


$(fobjs):	Makefile.euler.gnu

# USE-based dependencies


include $(DEPS)
include $(VAL_DEPS)

include include/Radial/templates/mk_by_templates


%.o : %.f90 
	$(FC) $(OPTS)  -c $*.f90 -o $*.o  $(INCLUDE)

%.o : %.F90 
	$(FC) $(OPTS)  -c $*.F90 -o $*.o $(INCLUDE)



# Linking the objects

# Cleaning
clean:  clean.o 
	rm -rf auto_deps

clean.o:
	rm -rf *.o  $(fobjs)  *.mod

