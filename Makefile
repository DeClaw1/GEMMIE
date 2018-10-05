

FC=gfortran
OPTS=-g -O3 -march=native -mtune=native -flto -fwhole-program
OPTS+=$(USER_OPTIONS)

SOURCES_MODULES = $(wildcard *_Module.F90) 
SOURCES_UTITLITIES=$(wildcard *Utilities.F90)
INITIALS=$(wildcard initial*.F90)

ALL_O = $(patsubst %.F90,%.o,$(SOURCES_MODULES)) $(patsubst %.F90,%.o,$(SOURCES_UTITLITIES)) 

all: $(ALL_O) ./test_rec.F90
	$(FC) $(OPTS) test_rec.F90 $(ALL_O) -o tr

Legendre_Polynomials_Module.o:Data_Types_Module.o $(INITIALS)
Global_Tabular_Integration_Module.o:Legendre_Polynomials_Module.o
Global_Lateral_Integration_1D_Module.o: Legendre_Polynomials_Module.o  $(INITIALS)
Global_Lateral_Integration_2D_Module.o: Global_Lateral_Integration_1D_Module.o Data_Types_Module.o $(INITIALS)


%.o:%.F90 
	$(FC) $(OPTS) -c $*.F90 -o $*.o 
clean:
	-rm *.mod *.o


