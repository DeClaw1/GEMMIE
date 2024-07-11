#!/bin/sh

loc_make=${1:-make.inc.develop}

mk_opts="LOCAL_OPTIONS=$loc_make  " 

shift
make -j 4 $mk_opts   all $@


