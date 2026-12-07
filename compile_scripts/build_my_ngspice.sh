#!/bin/bash

# Set the install directory
export INSTALL_DIR=/home/$USER/fdtd-fortran-ngspice

# Load modules
ml purge
ml intel/2024.2.1
ml autotools/2.71

# Build NGSPICE from source:
mkdir -p $INSTALL_DIR
cd $INSTALL_DIR
wget https://github.com/danchitnis/ngspice-sf-mirror/archive/refs/tags/ngspice-44.2.tar.gz
tar -xf ngspice-44.2.tar.gz
cd ngspice-sf-mirror-ngspice-44.2/
./autogen.sh
./configure --with-x --with-ngshared --enable-cider --prefix="$PWD/local" --libdir="$PWD/local/lib" CFLAGS="-m64 -O2" LDFLAGS="-m64 -s"
make -j 8
make install
