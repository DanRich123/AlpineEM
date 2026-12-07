#!/bin/bash

# Set the install directory
export INSTALL_DIR=/home/$USER/fdtd-fortran-ngspice

# Compiler flags: "-fpp -Duse_kmax_version -Duse_spice_version" is needed for conditional compilation, "-qopenmp" is needed for OpenMP CPU acceleration, and "-O3" is optional for agressive optimization of the code
OPT_FLAGS="-O3 -qopenmp -fpp -Duse_kmax_version -Duse_spice_version"

# Load modules
ml purge
ml intel/2024.2.1
ml autotools/2.71

# Now add NGSPICE executables and libraries to PATH
export PATH=$INSTALL_DIR/ngspice-sf-mirror-ngspice-44.2/local/bin:$PATH
export LD_LIBRARY_PATH=$INSTALL_DIR/ngspice-sf-mirror-ngspice-44.2/local/lib:$LD_LIBRARY_PATH

# Now compile the code - move to the correct folder manually before doing so
icx -I${INSTALL_DIR}/ngspice-sf-mirror-ngspice-44.2/src/include/ngspice -c ngspice_interfaces.c
ifx -c ngspice_interface.F90
ifx -c circuit.F90
ifx ${OPT_FLAGS} -c fdtd_solver.f90
ifx ${OPT_FLAGS} fdtd_solver.o circuit.o ngspice_interface.o ngspice_interfaces.o -L${INSTALL_DIR}/ngspice-sf-mirror-ngspice-44.2/local/lib -lngspice -o FDTD-KMAX-SPICE-MP
