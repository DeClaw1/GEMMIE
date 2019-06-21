

#FC=gfortran
#OPTS=-g  -O3 -march=native -mtune=native -flto -fwhole-program
#OPTS=-g -O0 -fcheck=all  -Wall -Wno-tabs -Wno-unused-variable	-ffpe-trap=zero,underflow,overflow
#OPTS+=$(USER_OPTIONS)


SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTILITIES=$(wildcard *_Utilities.F90)
INCLUDES=$(wildcard include/*.F90)
MODULES_O=$(patsubst %.F90,%.o,$(SOURCES_MODULES))
UTILITIES_O=$(patsubst %.F90,%.o,$(SOURCES_UTILITIES))
ALL_O =  $(MODULES_O) $(UTILITIES_O) 

INCLUDE=-I./include -I./../Utilities -I./../Numerical_Integration

lib: $(ALL_O)
	$(AR) rcs lib_lateral.a $(ALL_O)


Testing_Utilities.o:$(MODULES_O)
$(MODULES_O):$(INCLUDES)
Legendre_Polynomials_Module.o:Lateral_Data_Types_Module.o 
Global_Tabular_Integration_Module.o:Legendre_Polynomials_Module.o
Global_Lateral_Integration_Coefficients_Module.o:Legendre_Polynomials_Module.o
Global_Lateral_Integration_2D_Module.o: Global_Lateral_Integration_Coefficients_Module.o  
Table_Integration_Module.o: Expand_Green_Scalars_Module.o

%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o $(INCLUDE)
clean:
	-rm *.mod *.o *.a


