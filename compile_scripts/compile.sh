#!/bin/bash

# compiler flags: "-fpp" needed for conditional compilation and "-O3" is optional for agressive optimization of the code
OPT_FLAGS="-O3 -fpp"

# Load modules
ml purge
ml intel

# Compile the code
ifx ${OPT_FLAGS} fdtd_solver.f90 -o FDTD
