#!/bin/sh

loc_make=${1:-make.inc.develop}

mk_opts="LOCAL_OPTIONS=$loc_make  PLATFORM=RELEASE USE_PGIEM2G=true" 


make -j $mk_opts  gemmie


cd Utilities
u_list=$( grep PROGRAM *.F90|tr '.' ':' |awk -F':' '{print $1}'|uniq )
cd ..

for ut_prog in $u_list
do
	make -j $mk_opts  RM_UNUSED=true USE_PROJ=true  $ut_prog
done

