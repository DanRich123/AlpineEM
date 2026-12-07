#!/bin/bash

# Set the install directory
export INSTALL_DIR=/home/$USER/fdtd-fortran-ngspice-acc

# Compiler flags: "--Mpreprocess -Duse_kmax_version -Duse_spice_version" is needed for conditional compilation, "-acc=gpu" is needed for gpu acceleration, and "-O3" is optional for agressive optimization of the code
OPT_FLAGS="-O3 -acc=gpu -Mpreprocess -Duse_kmax_version -Duse_spice_version"

# Load modules
ml purge
ml cuda
ml nvhpc_sdk
ml gcc/11.2.0
ml autotools/2.71

# Now add NGSPICE executables and libraries to PATH
export PATH=$INSTALL_DIR/ngspice-sf-mirror-ngspice-44.2/local/bin:$PATH
export LD_LIBRARY_PATH=$INSTALL_DIR/ngspice-sf-mirror-ngspice-44.2/local/lib:$LD_LIBRARY_PATH

# Now compile the code - move to the correct folder manually before doing so
nvc -I${INSTALL_DIR}/ngspice-sf-mirror-ngspice-44.2/src/include/ngspice -c ngspice_interfaces.c
nvfortran -c ngspice_interface.F90
nvfortran -c circuit.F90
nvfortran ${OPT_FLAGS} -c fdtd_solver.f90
nvfortran ${OPT_FLAGS} fdtd_solver.o circuit.o ngspice_interface.o ngspice_interfaces.o -L${INSTALL_DIR}/ngspice-sf-mirror-ngspice-44.2/local/lib -lngspice -o FDTD-KMAX-SPICE-ACC
