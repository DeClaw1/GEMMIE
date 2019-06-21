
OPTS+=$(USER_OPTIONS)


SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTILITIES=$(wildcard *_Utilities.F90)
INCLUDES=$(wildcard include/*.F90)
MODULES_O=$(patsubst %.F90,%.o,$(SOURCES_MODULES))
UTILITIES_O=$(patsubst %.F90,%.o,$(SOURCES_UTILITIES))
ALL_O =  $(MODULES_O) $(UTILITIES_O) 

LIB=
#$(HOME)/lib/OpenBLAS/lib -lopenblas_omp

lib: $(ALL_O) 
	$(AR) rcs lib_gauss.a $(ALL_O)

Gauss_Integration_Module.o : Gauss_Legendre_Quadrature_Module.o

%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o 
clean:
	-rm *.mod *.o
