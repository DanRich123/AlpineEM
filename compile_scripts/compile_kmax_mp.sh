#!/bin/bash

# Compiler flags: "-fpp -Duse_kmax_version" is needed for conditional compilation, "-qopenmp" is needed for OpenMP CPU acceleration,  and "-O3" is optional for agressive optimization of the code
OPT_FLAGS="-O3 -qopenmp -fpp -Duse_kmax_version"

# Load modules
ml purge
ml intel

# Compile the code
ifx ${OPT_FLAGS} fdtd_solver.f90 -o FDTD-KMAX-MP
