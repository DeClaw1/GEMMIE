ifndef PLATFORM
PLATFORM=DEBUG
endif

FC=gfortran

ifeq ($(PLATFORM), DEBUG)
	OPTS=-g -O0 -fcheck=all  -Wall -Wno-tabs -Wno-unused-variable	-ffpe-trap=zero,underflow,overflow
else
	OPTS=-g -O3 -march=native -mtune=native -flto -fwhole-program
endif

OPTS+=$(USER_OPTIONS)


SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTILITIES=$(wildcard *_Utilities.F90)
INCLUDES=$(wildcard include/*.F90)
MODULES_O=$(patsubst %.F90,%.o,$(SOURCES_MODULES))
UTILITIES_O=$(patsubst %.F90,%.o,$(SOURCES_UTILITIES))
ALL_O =  $(MODULES_O) $(UTILITIES_O) 

LIB_FSON=-L./../FSON -lfson

INCLUDE=./include $(FFTW_INC) $(BLAS_INC)  -I./../FSON 



all: $(ALL_O)  
	$(AR) rcs lib_utilities.a $(ALL_O)
Clenshaw_Summation_Module.o:Precision_Control_Module.o
Logger_Module.o:Timer_Module.o Precision_Control_Module.o
Timer_Module.o: Precision_Control_Module.o
Spline_Module.o:Precision_Control_Module.o


%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o -I$(INCLUDE)
	
clean:
	-rm *.mod *.o *.a


