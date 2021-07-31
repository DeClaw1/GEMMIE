
ifndef PLATFORM
	PLATFORM=DEBUG
endif


ifndef LOCAL_OPTIONS
	LOCAL_OPTIONS = make.inc.develop
endif

include $(LOCAL_OPTIONS)


TRAPS= -ffpe-trap=zero,underflow,overflow,denormal,invalid -finit-real=snan -finit-derived

LIBS+= -L$(HOME)/Job/lib/OpenBLAS2/lib -lopenblas_omp

ifdef USE_FFTW_OPENMP
	LIBS+=  -L$(HOME)/lib/FFTW2/lib64 -lfftw3_omp -lfftw3
	OPTS+= -D USE_FFTW_OPENMP
else
	LIBS+=  -L$(HOME)/lib/FFTW2/lib64 -lfftw3
endif

INCLUDE= -I.  -I$(HOME)/lib/FFTW2/include
HDF5_LIBS =-L/home/kruglyakovms/Job/src/HDF5/hdf5-1.10.5/hdf5/lib64  -lhdf5hl_fortran -lhdf5_hl -lhdf5_fortran -lhdf5
HDF5_INCS=-I/home/kruglyakovms/Job/src/HDF5/hdf5-1.10.5/hdf5/include


####################################################################################
OPTS+= $(NO_WARN)
OPTS+=$(USER_OPTIONS)
ifdef use_traps
	OPTS+=$(TRAPS)
endif


INCLUDE+= -I. -I./General_Utilities

ifdef USE_PGIEM2G
	INCLUDE+= $(PGIEM2G_INC)
	OPTS+= -fopenmp
endif

ifneq ($(use-git-files), no)

SRC:=$(shell git ls-files |grep -E "\w+\.for|\.FOR|\.f90|\.F90" )

else

$(warning "All fortran source files from current directory and subdirectories  will be used in building dependencies")

endif

ifeq ($(MAKECMDGOALS),clean)
	CLEAN_O:=$(SRC:%.F90=%.o)
	CLEAN_O:=$(CLEAN_O:%.for=%.o)	
endif
ifdef USE_HDF5_IO
	OPTS+=-D USE_HDF5_IO
	USE_HDF5:=1
endif

ifeq ($(filter gemmie, $(MAKECMDGOALS)), gemmie)
endif

ifeq ($(filter convert_br, $(MAKECMDGOALS)), convert_br)
	USE_HDF5:=1
endif
ifeq ($(filter prepare_grid, $(MAKECMDGOALS)), prepare_grid)
	USE_HDF5:=1
endif

ifeq ($(filter tester, $(MAKECMDGOALS)), tester)
	USE_HDF5:=1
endif

ifeq ($(filter calc_reponses, $(MAKECMDGOALS)), calc_reponses)
	USE_HDF5:=1
endif

ifneq ($(USE_HDF5), 1)
	EXCLUDE_MODULES+= ./GEMMIE_UTILS/HDF5_IO_UTILS.F90
endif

ifneq ($(NETCDF_IO), 1)
	EXCLUDE_MODULES+= ./GEMMIE_UTILS/NETCDF_IO_UTILS.F90
endif


ifeq ($(filter gemmie, $(MAKECMDGOALS)), gemmie)
MAIN_PROG=./gemmie.F90
DEPS=gemmie.deps
fobjs:=$(shell ./mk_fortan_deps.pl -r  -f $(SRC) --include-paths $(INCLUDE)  -t $(MAIN_PROG) -o $(DEPS)  -e $(EXCLUDE_MODULES))
ifeq ($(fobjs), ) 

$(error "Error in the autogeneration of the dependences")
else

endif
endif

ifeq ($(filter validator, $(MAKECMDGOALS)), validator)
	VALIDATOR_PROG:=./Utilities/validate_input.F90
	VAL_DEPS:=validator.deps
	validate_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(VALIDATOR_PROG) -o $(VAL_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter tester, $(MAKECMDGOALS)), tester)
	TESTER_PROG=./Utilities/tester.F90
	TESTER_DEPS=tester.deps
	tester_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(TESTER_PROG) -o $(TESTER_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter convert_model, $(MAKECMDGOALS)), convert_model)
	CNV_MODEL_PROG=./Utilities/prepare_initial_model.F90
	CNV_MODEL_DEPS=convert_model.deps
	cnv_model_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CNV_MODEL_PROG) -o $(CNV_MODEL_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter calc_responses, $(MAKECMDGOALS)), calc_responses)
	CLC_RESP_PROG= ./Utilities/calc_responses.F90
	CLC_RESP_DEPS=calc_responses.deps
	clc_resp_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CLC_RESP_PROG) -o $(CLC_RESP_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter prepare_grid, $(MAKECMDGOALS)), prepare_grid)
	PG_PROG=./GAMERA_UTILITIES/prepare_grid.F90
	PG_DEPS=pg.deps
	pg_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(PG_PROG) -o $(PG_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter convert_br, $(MAKECMDGOALS)), convert_br)
	CBR_PROG=./GAMERA_UTILITIES/Convert_Br.F90
	CBR_DEPS=cbr.deps
	cbr_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CBR_PROG) -o $(CBR_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(USE_HDF5), 1)
	LIBS+= $(HDF5_LIBS)
endif

LIBS:= -Wl,-Bstatic $(LIBS)  -Wl,-Bdynamic

ifeq ($(USE_HDF5), 1)
	INCLUDE+= $(HDF5_INCS)
	LIBS+= -lz -ldl
endif

gemmie: $(fobjs) 
	$(FC) $(OPTS)   $(fobjs)  -o gemmie $(PGIEM2G_LIB) $(LIBS)
	echo "DONE!!"

validator: $(validate_objs)
	$(FC) $(OPTS)   $(validate_objs)  -o validate_gemmie_input  $(LIBS)
	echo "DONE!!"

convert_model: $(cnv_model_objs)
	$(FC) $(OPTS)   $(cnv_model_objs)  -o convert_model  $(LIBS)

calc_responses: $(clc_resp_objs)
	$(FC) $(OPTS)   $(clc_resp_objs)  -o calc_responses  $(LIBS)

tester: $(tester_objs)
	$(FC) $(OPTS)   $(tester_objs)  -o tester  $(LIBS)

prepare_grid: $(pg_objs)
	$(FC) $(OPTS)   $(pg_objs)  -o prepare_grid  $(LIBS)

convert_br: $(cbr_objs)
	$(FC) $(OPTS)   $(cbr_objs)  -o convert_br  $(LIBS)

$(fobjs):	 Makefile $(LOCAL_OPTIONS)

pgiem2g: General_Utilities/Logger_Module.o GFGMRES/seq_fgmres.o FSON/fson.o
ifdef USE_PGIEM2G 
	cd $(PGIEM2G_DIR) && $(MAKE) -j PLATFORM=$(PGIEM2G_PLATFORM) EXTERNAL_SRC=$(PWD) libgiem2g.a
endif
# USE-based dependencies


include $(DEPS)
include $(VAL_DEPS)
include $(TESTER_DEPS)
include $(PG_DEPS)
include $(CNV_MODEL_DEPS)
include $(CLC_RESP_DEPS)

include include/Radial/templates/mk_by_templates

Cartesian/Cartesian_Operators.o: pgiem2g

%.o : %.for 
	$(FC) $(OPTS)  -c $*.for -o $*.o $(INCLUDE)
%.o : %.F90 
	$(FC) $(OPTS)  -c $*.F90 -o $*.o $(INCLUDE)


# Cleaning
clean:  
	rm -rf $(CLEAN_O)
	rm -rf *.mod *.MOD	
	rm -rf *.deps


