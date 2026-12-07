#!/bin/bash

# compiler flags: "-Mpreprocess -Duse_kmax_version" is needed for conditional compilation, "-acc=gpu" is needed for gpu acceleration,  and "-O3" is optional for agressive optimization of the code
OPT_FLAGS="-O3 -acc=gpu -Mpreprocess -Duse_kmax_version"

# Load modules
module purge
module load cuda
module load nvhpc_sdk

# Compile the code
nvfortran ${OPT_FLAGS} fdtd_solver.f90 -o FDTD-KMAX-ACC
