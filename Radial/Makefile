

SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTILITIES=$(wildcard *_Utilities.F90)
INCLUDES=$(wildcard include/*.F90)
MODULES_O=$(patsubst %.F90,%.o,$(SOURCES_MODULES))
UTILITIES_O=$(patsubst %.F90,%.o,$(SOURCES_UTILITIES))
ALL_O =  $(MODULES_O) $(UTILITIES_O) 


INCLUDE=./include $(FFTW_INC) $(BLAS_INC)  -I./../FSON -I./../Utilities 


lib: $(ALL_O)
	$(AR) rcs lib_radial.a $(ALL_O)

git_add_inc:$(INCLUDES)
	git add $(INCLUDES)

$(MODULES_O):$(INCLUDES) Makefile
DEBUG_Utilities.o: Logger_Module.o
Modified_Functions_Module.o: Exponential_Integral_Module.o
Radial_Data_Types_Module.o: DEBUG_Utilities.o 
SphericalBessel_Module.o:  Radial_Data_Types_Module.o Modified_Functions_Module.o Horner_Scheme_Module.o

Spherical_Bessel_Single_Integration_Module.o:SphericalBessel_Module.o 
Spherical_Bessel_Double_Integration_Module.o:SphericalBessel_Module.o Spherical_Bessel_Single_Integration_Module.o Layered_Media_Module.o

Layered_Media_Module.o:SphericalBessel_Module.o Radial_Data_Types_Module.o

Logger_Module.o:Timer_Module.o
Load_Input_Module.o:Logger_Module.o  Radial_Data_Types_Module.o

%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o -I$(INCLUDE)
	
clean:
	-rm *.mod *.o *.a


