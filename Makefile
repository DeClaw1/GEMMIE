

FC=gfortran
OPTS=-g  -O3 -march=native -mtune=native -flto -fwhole-program
OPTS+=$(USER_OPTIONS)

ifeq ($(MAKECMDGOALS), lib_quad)
	OPTS+=-D QUAD
endif

SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTILITIES=$(wildcard *_Utilities.F90)
INCLUDES=$(wildcard include/*.F90)
MODULES_O=$(patsubst %.F90,%.o,$(SOURCES_MODULES))
UTILITIES_O=$(patsubst %.F90,%.o,$(SOURCES_UTILITIES))
ALL_O =  $(MODULES_O) $(UTILITIES_O) 

LIB= $(HOME)/lib/OpenBLAS/lib -lopenblas_omp

all: $(ALL_O) ./test_rec.F90
	$(FC) $(OPTS) test_rec.F90 $(ALL_O) -L$(LIB) -o tr -I./include


lib: lateral_integration_api.o $(MODULES_0)
	$(AR) rcs liblatintegration.a lateral_integration_api.o $(MODULES_O)

lib_quad: lateral_integration_api.o $(MODULES_0)
	$(AR) rcs liblatintegrationq.a lateral_integration_api.o $(MODULES_O)

lateral_integration_api.o:$(MODULES_O)
Testing_Utilities.o:$(MODULES_O)
$(MODULES_O):$(INCLUDES)
Legendre_Polynomials_Module.o:Data_Types_Module.o 
Global_Tabular_Integration_Module.o:Legendre_Polynomials_Module.o
Global_Lateral_Integration_Coefficients_Module.o:Legendre_Polynomials_Module.o
Global_Lateral_Integration_2D_Module.o: Global_Lateral_Integration_Coefficients_Module.o  

%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o -I./include
clean:
	-rm *.mod *.o


