
ifndef PLATFORM
	PLATFORM=DEBUG
endif


ifeq ($(MAKECMDGOALS),clean)
use-git-files=no
else
ifndef LOCAL_OPTIONS
	LOCAL_OPTIONS = make.inc.develop
endif

include $(LOCAL_OPTIONS)

endif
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
$(shell echo $(SRC) >all_gemmie_sources)
else
SRC:=$(shell cat all_gemmie_sources)
endif


ifndef NO_HDF5
	OPTS+=-D USE_HDF5_IO
	USE_HDF5:=1
endif


ifneq ($(USE_HDF5), 1)
	EXCLUDE_MODULES+= ./GEMMIE_UTILS/HDF5_IO_UTILS.F90
endif

ifneq ($(NETCDF_IO), 1)
	EXCLUDE_MODULES+= ./GEMMIE_UTILS/NETCDF_IO_UTILS.F90
endif

ALL_DEPS:=all.deps

ifeq ($(MAKECMDGOALS),clean)
	CLEAN_O:=$(SRC:%.F90=%.o)
	CLEAN_O:=$(CLEAN_O:%.for=%.o)
else
$(shell rm -f $(ALL_DEPS) )	

$(foreach prog, $(MAKECMDGOALS), $(eval $(prog)_src:=./Utilities/$(prog).F90))
gemmie_src:=./gemmie.F90
convert_B2J_src:=./GAMERA_UTILITIES/convert_B2J.F90

$(foreach prog, $(MAKECMDGOALS), $(eval $(prog)_objs:=$(shell  ./mk_fortan_deps.pl -r  -f $(SRC) --include-paths $(INCLUDE)  -t $($(prog)_src) -o $(ALL_DEPS)  -e $(EXCLUDE_MODULES) )))

all_objs:=$(foreach prog, $(MAKECMDGOALS), $($(prog)_objs))

endif

ifeq ($(filter reshape_dataset, $(MAKECMDGOALS)), reshape_dataset)
	LIBS:=
endif

ifeq ($(USE_HDF5), 1)
	LIBS+= $(HDF5_LIBS)
endif

ifndef DYNAMIC_LIBS
ifneq ($(FC), ftn)
LIBS:= -Wl,-Bstatic $(LIBS)  -Wl,-Bdynamic 
else
LIBS:= -h static $(LIBS) 
endif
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
LIBS:=$(PGIEM2G_LIB) $(LIBS)

ifneq ($(MAKECMDGOALS),clean)
$(MAKECMDGOALS): $(all_objs)
	$(FC) $(LOPTS)   $($(@)_objs) -o $@  $(LIBS)
ifdef INSTALL_PATH
	cp  $@ $(INSTALL_PATH)/
endif
endif


ifdef USE_PGIEM2G 
$(PGIEM2G_LIB_FILE):  General_Utilities/Logger_Module.o GFGMRES/seq_fgmres.o FSON/fson.o $(PGIEM2G_MAKE)
	@echo $(PGIEM2G_LIB_FILE)
	cd $(PGIEM2G_DIR) && $(MAKE) -j LOCAL_OPTIONS=$(PGIEM2G_LOCAL_MAKE) PLATFORM=$(PGIEM2G_PLATFORM) EXTERNAL_SRC=$(PWD) libgiem2g.a
endif

reshape_dataset: Utilities/reshape_dataset.o 



# USE-based dependencies
ifneq ($(MAKECMDGOALS),clean)
include $(ALL_DEPS)
endif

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


