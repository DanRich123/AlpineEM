# Rotated basic-port regression (Provided By Dr. Ryan Westafer)

This case uses two free-space PEC strips, each 11 mm long and 2 mm wide, with a 2 mm differential gap. The basic port spans the full strip width. The script rotates the entire geometry, excitation and grid coordinates to give x-, y- and z-directed feeds. It uses 1.0 and 0.5 mm isotropic Yee cells with the same physical geometry and 60 mm air box. The port has three and five transverse electric samples, respectively. No material file or Python packages are required.

From the AlpineEM repository root, compile the standard CPU solver and run the example with a new output directory.

```sh
gfortran -O3 -cpp -fopenmp -ffree-line-length-none main_fdtd/fdtd_solver.f90 -o FDTD
OMP_NUM_THREADS=4 python3 examples/rotated_basic_port/check.py ./FDTD ./rotated-basic-port-output
```

The script saves six complete inputs, solver logs and a complex-impedance CSV. At 5.7, 6.0 and 6.3 GHz it checks agreement within 0.5% of the complex y-port impedance for each rotation. At 6.0 GHz the fine-grid resistance must be within 20% of the coarse-grid value. The refinement check detects the spurious extra dependence on the number of transverse port samples, which an axis-only check would miss.

To record the same numerical results with a baseline executable, use `--record-only` and a different output directory. The default checker returns a nonzero status when an assertion fails.

## SPICE-linked port

The SPICE test uses the same six rotated and refined decks with a 50 Ω Thevenin source in ngspice. It saves the circuit clock and current sense nodes for the magnetic contour and the capacitor. The driver checks Kirchhoff's current law, uses the measured circuit timestamps for Fourier integration, and compares the logged capacitance to the analytic Yee-footprint value. It also checks rotational agreement and the 6 GHz magnetic conductance under refinement.

Build with the ngspice shared library (and its pkg-config file) available. For example, from the AlpineEM root on Linux with GNU Fortran:

```sh
source_dir="$PWD/main_fdtd"
build_dir=$(mktemp -d)
(
  cd "$build_dir" || exit
  cc -c "$source_dir/ngspice_interfaces.c" &&
  gfortran -c "$source_dir/ngspice_interface.F90" "$source_dir/circuit.F90" &&
  gfortran -O3 -cpp -Duse_spice_version -fopenmp -ffree-line-length-none \
    "$source_dir/fdtd_solver.f90" ngspice_interface.o circuit.o ngspice_interfaces.o \
    $(pkg-config --libs ngspice) -o FDTD-SPICE
)
OMP_NUM_THREADS=4 python3 examples/rotated_basic_port/check_spice.py \
  "$build_dir/FDTD-SPICE" ./rotated-spice-port-output
```

An unpatched executable can be run with `--record-only` to archive the impedance and magnetic admittance. Its CSV reports NaN for the numerical capacitance when the executable lacks the capacitance log line. The fixture uses the standard time-domain CPU solver and was exercised with ngspice 47.

## Recorded runs

The validation CSVs in this directory come from the included free-space
dipole fixture on the proposed branch, built with GNU Fortran 14.2, OpenMP,
and ngspice 47. Each CSV covers three axes and both Yee grids.
