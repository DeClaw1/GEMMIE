#!/bin/bash

module purge
module load new
module load gcc/6.3.0  open_mpi/3.0.0   fftw/3.3.4  openblas/0.2.13_seq
module load hdf5
module list
