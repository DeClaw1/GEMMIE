#!/bin/sh

#crm= ~/src/GEMMIE/calc_responses

rm $2
for fileX in *X.h5
do
	fileY=${fileX/X/Y}
/home/mikhail/Job/src/Global_GIEM2G/GEMMIE/calc_responses --add $fileX $fileY $1 $2  $3
done

/home/mikhail/Job/src/Global_GIEM2G/GEMMIE/calc_responses --extract-by-number $2 $4 $5
