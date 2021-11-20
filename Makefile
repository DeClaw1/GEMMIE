
ifndef PLATFORM
	PLATFORM=DEBUG
endif


ifndef LOCAL_OPTIONS
	LOCAL_OPTIONS = make.inc.develop
endif

include $(LOCAL_OPTIONS)



####################################################################################
OPTS+= $(NO_WARN)
OPTS+=$(USER_OPTIONS)
ifdef use_traps
	OPTS+=$(TRAPS)
endif


INCLUDE+= -I. -I./General_Utilities

ifdef USE_PGIEM2G
	INCLUDE+= $(PGIEM2G_INC)
endif

ifeq ($(use-git-files), yes)

SRC:=$(shell git ls-files |grep -E "\w+\.for|\.FOR|\.f90|\.F90" )

else

$(warning "All fortran source files from current directory and subdirectories  will be used in building dependencies")

endif

ifeq ($(MAKECMDGOALS),clean)
	CLEAN_O:=$(SRC:%.F90=%.o)
	CLEAN_O:=$(CLEAN_O:%.for=%.o)	
endif

ifndef NO_HDF5
	OPTS+=-D USE_HDF5_IO
	USE_HDF5:=1
endif

ifeq ($(filter gemmie, $(MAKECMDGOALS)), gemmie)
endif

ifeq ($(filter convert_B2J, $(MAKECMDGOALS)), convert_B2J)
	USE_HDF5:=1
endif
ifeq ($(filter prepare_grid, $(MAKECMDGOALS)), prepare_grid)
	USE_HDF5:=1
endif

ifeq ($(filter tester, $(MAKECMDGOALS)), tester)
	USE_HDF5:=1
endif

ifeq ($(filter project_cond, $(MAKECMDGOALS)), project_cond)
	USE_HDF5:=1
endif

ifeq ($(filter calc_reponses, $(MAKECMDGOALS)), calc_reponses)
	USE_HDF5:=1
endif

ifeq ($(filter prepare_init_model, $(MAKECMDGOALS)), prepare_init_model)
	USE_HDF5:=1
endif

ifeq ($(filter simple_earth, $(MAKECMDGOALS)), simple_earth)
	USE_HDF5:=1
endif
ifeq ($(filter prepare_xdmf, $(MAKECMDGOALS)), prepare_xdmf)
	USE_HDF5:=1
endif

ifeq ($(filter responses2txt, $(MAKECMDGOALS)), responses2txt)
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

ifeq ($(filter project_cond, $(MAKECMDGOALS)), project_cond)
	PR_COND_PROG=./Utilities/project_cond.F90
	PR_COND_DEPS=project_cond.deps
	project_cond_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(PR_COND_PROG) -o $(PR_COND_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter prepare_init_model, $(MAKECMDGOALS)), prepare_init_model)
	CNV_MODEL_PROG=./Utilities/prepare_initial_model.F90
	CNV_MODEL_DEPS=prepare_init_model.deps
	cnv_model_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CNV_MODEL_PROG) -o $(CNV_MODEL_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter simple_earth, $(MAKECMDGOALS)), simple_earth)
	SIMPLE_EARTH_PROG=./Utilities/prepare_simple_earth.F90
	SIMPLE_EARTH_DEPS=simple_earth.deps
	simple_earth_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(SIMPLE_EARTH_PROG) -o $(SIMPLE_EARTH_DEPS) -e $(EXCLUDE_MODULES) )
	OPTS+=-fno-finite-math-only
endif

ifeq ($(filter prepare_xdmf, $(MAKECMDGOALS)), prepare_xdmf)
	XDMF_PROG=./Utilities/prepare_xdmf.F90
	XDMF_DEPS=prepare_xdmf.deps
	xdmf_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(XDMF_PROG) -o $(XDMF_DEPS) -e $(EXCLUDE_MODULES) )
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

ifeq ($(filter convert_B2J, $(MAKECMDGOALS)), convert_B2J)
	CBR_PROG=./GAMERA_UTILITIES/convert_B2J.F90
	CBR_DEPS=cbr.deps
	cbr_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CBR_PROG) -o $(CBR_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter responses2txt, $(MAKECMDGOALS)), responses2txt)
	RESP2TXT_PROG= ./Utilities/responses2txt.F90
	RESP2TXT_DEPS= resp2txt.deps
	resp2txt_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(RESP2TXT_PROG) -o $(RESP2TXT_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(filter calc_MT1D, $(MAKECMDGOALS)), calc_MT1D)
	CALC_MT1D_PROG= ./Utilities/calc_MT1D.F90
	CALC_MT1D_DEPS= calc_mt1d.deps
	calc_mt1d_objs:=$(shell ./mk_fortan_deps.pl -r -f $(SRC) --include-paths $(INCLUDE) -t $(CALC_MT1D_PROG) -o $(CALC_MT1D_DEPS) -e $(EXCLUDE_MODULES) )
endif

ifeq ($(USE_HDF5), 1)
	LIBS+= $(HDF5_LIBS)
endif

ifndef DYNAMIC_LIBS
LIBS:= -Wl,-Bstatic $(LIBS)  -Wl,-Bdynamic 
endif

ifeq ($(USE_HDF5), 1)
	INCLUDE+= $(HDF5_INCS)
	LIBS+= $(DYN_LIBS)
endif

ifdef USE_PGIEM2G 
	PGIEM2G_MAKE=$(PGIEM2G_DIR)/Makefile
ifdef PGIEM2G_LOCAL_MAKE
	PGIEM2G_MAKE+=$(PGIEM2G_DIR)/$(PGIEM2G_LOCAL_MAKE)
else
	PGIEM2G_MAKE+=$(PGIEM2G_DIR)/make.inc
endif
endif

LOPTS:=$(LOPTS) $(OPTS)

gemmie: $(fobjs) 
	$(FC) $(LOPTS)   $(fobjs)  -o gemmie $(PGIEM2G_LIB) $(LIBS)
	echo "DONE!!"

validator: $(validate_objs)
	$(FC) $(LOPTS)   $(validate_objs)  -o validate_gemmie_input  $(LIBS)
	echo "DONE!!"

prepare_init_model: $(cnv_model_objs)
	$(FC) $(LOPTS)   $(cnv_model_objs)  -o prepare_init_model  $(PGIEM2G_LIB) $(LIBS)

simple_earth: $(simple_earth_objs)
	$(FC) $(LOPTS)   $(simple_earth_objs)  -o simple_earth  $(LIBS)

prepare_xdmf: $(xdmf_objs)
	$(FC) $(LOPTS)   $(xdmf_objs)  -o prepare_xdmf  $(LIBS)

calc_responses: $(clc_resp_objs)
	$(FC) $(LOPTS)   $(clc_resp_objs)  -o calc_responses  $(LIBS)

tester: $(tester_objs)
	$(FC) $(LOPTS)   $(tester_objs)  -o tester  $(LIBS)

project_cond: $(project_cond_objs)
	$(FC) $(LOPTS)   $(project_cond_objs)  -o project_cond  $(LIBS)

responses2txt: $(resp2txt_objs)
	$(FC) $(LOPTS)   $(resp2txt_objs)  -o responses2txt  $(LIBS)

calc_MT1D: $(calc_mt1d_objs)
	$(FC) $(LOPTS)   $(calc_mt1d_objs)  -o calc_MT1D  $(PGIEM2G_LIB) $(LIBS) 

prepare_grid: $(pg_objs)
	$(FC) $(LOPTS)   $(pg_objs)  -o prepare_grid  $(LIBS)

convert_B2J: $(cbr_objs)
	$(FC) $(LOPTS)   $(cbr_objs)  -o convert_B2J  $(LIBS)

ifdef USE_PGIEM2G 
$(PGIEM2G_LIB_FILE):  General_Utilities/Logger_Module.o GFGMRES/seq_fgmres.o FSON/fson.o $(PGIEM2G_MAKE)
	@echo $(PGIEM2G_LIB_FILE)
	cd $(PGIEM2G_DIR) && $(MAKE) -j LOCAL_OPTIONS=$(PGIEM2G_LOCAL_MAKE) PLATFORM=$(PGIEM2G_PLATFORM) EXTERNAL_SRC=$(PWD) libgiem2g.a
endif
# USE-based dependencies


include $(DEPS)
include $(VAL_DEPS)
include $(TESTER_DEPS)
include $(PR_COND_DEPS)
include $(PG_DEPS)
include $(CBR_DEPS)
include $(CNV_MODEL_DEPS)
include $(SIMPLE_EARTH_DEPS)
include $(CLC_RESP_DEPS)
include $(XDMF_DEPS)
include $(RESP2TXT_DEPS)
include $(CALC_MT1D_DEPS)

include include/Radial/templates/mk_by_templates

ifdef USE_PGIEM2G 
Cartesian/Cartesian_Operators.o: $(PGIEM2G_LIB_FILE)
endif

%.o : %.for Makefile $(LOCAL_OPTIONS)
	$(FC) $(OPTS)  -c $*.for -o $*.o $(INCLUDE)
%.o : %.F90 Makefile $(LOCAL_OPTIONS)
	$(FC) $(OPTS)  -c $*.F90 -o $*.o $(INCLUDE)


# Cleaning
clean:  
	rm -rf $(CLEAN_O)
	rm -rf *.mod *.MOD	
	rm -rf *.deps


