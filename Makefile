ifndef PLATFORM
PLATFORM=DEBUG
endif

FC=gfortran

ifeq ($(PLATFORM), DEBUG)
	OPTS=-g -O0 -fcheck=all  -Wall     -Wno-tabs -Wno-unused-variable 
#	-ffpe-trap=zero,underflow,overflow,denormal
else
	OPTS=-g -O3 -march=native -mtune=native -flto -fwhole-program 
       #	-ffpe-trap=denormal,underflow
	#zero,underflow,overflow,denormal
endif

OPTS+=$(USER_OPTIONS)

LIBS= -L./Radial -l_radial -L./Lateral -l_lateral -L./Numerical_Integration/ -l_gauss
LIBS+= -L./FSON -lfson -L./Utilities -l_utilities
LIBS+= -L$(HOME)/lib/OpenBLAS/lib -lopenblas_omp


INCLUDE=./Utilities -I./Numerical_Integration  -I./Radial  -I./Lateral -I./FSON



all: fson radial lateral tester.F90
	$(FC) $(OPTS) tester.F90  -o test -I$(INCLUDE) $(LIBS)
	echo "DONE!!"


test_lat:  lateral test_lat.F90
	$(FC) $(OPTS) test_lat.F90  -o test_lat -I$(INCLUDE) -L./Lateral -l_lateral -L./Numerical_Integration/ -l_gauss  -L./Utilities -l_utilities

utilities:
	$(MAKE) -C ./Utilities  FC=$(FC)  OPTS='$(OPTS)' AR=$(AR) 

radial: utilities
	$(MAKE) -C ./Radial lib  FC=$(FC)  OPTS='$(OPTS)' AR=$(AR) 

lateral: utilities num_int
	$(MAKE) -C ./Lateral lib   FC=$(FC)  OPTS='$(OPTS)' AR=$(AR) 

num_int:
	$(MAKE) -C ./Numerical_Integration lib   FC=$(FC)  OPTS='$(OPTS)' AR=$(AR) 

%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o -I$(INCLUDE)
	
fson:
	$(MAKE) -C ./FSON --jobs=1 FC=$(FC)  FOPTS='$(OPTS)' AR=$(AR) 

clean:
	-rm *.mod *.o *.a
	$(MAKE) -C ./Lateral  clean 
	$(MAKE) -C ./Radial  clean 
	$(MAKE) -C ./Utilities  clean 
	$(MAKE) -C ./Numerical_Integration  clean 
	$(MAKE) -C ./FSON  clean 

