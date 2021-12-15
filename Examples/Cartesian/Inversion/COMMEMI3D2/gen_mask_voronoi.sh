#!/bin/sh


fout=${1/.h5/_vr_$2.h5};
echo $fout

 ../../../../prepare_init_model --input commemi3d2_inv_tdm3.json  1 $1  $fout  --voronoi-mask  Z_64_sites.h5  $2
