# Radiating Dipole Antenna W/ SPICE Source (AlpineEM FDTD) - Small correction in progress

This example uses AlpineEM to perform FDTD simulations that calculate the realized gain and reflection coefficient for a radiating dipole-like antenna with a spice source. It builds on the previous example [`radiating_dipole_antenna/`](../radiating_dipole_antenna). It outputs time-domain data for post-processing, along with binary geometry files for the **object** (dipole present) case.

This example is designed to teach the core mechanisms of the solver including basic port types, antenna excitations, spice sources, and the three builder options (single-threaded CPU, multi-threaded CPU (OpenMP), and the GPU (OpenACC)).

## Workflow

### 1. Compile the FDTD solver
Choose one of three build options depending on the resources available to you:
- **Single-threaded CPU**
- **Multi-threaded CPU** (OpenMP)
- **GPU** (OpenACC)

There are batch scripts included for building all versions (`compile_spice.sh`, `compile_spice_mp.sh`, and `compile_spice_acc.sh`).

> **Note** SPICE must be installed. There are two example batch scripts included in this folder, `build_my_ngspice.sh` and `build_my_ngspice_acc.sh`, for installing and exporting paths for the different build options. They will likely need to be modified to include the user's specific information.

### 2. Run the object case — `master.py`

Configures and runs the simulation with the dipole present.

- Generates a text file of inputs, then executes the binary compiled in Step 1.
- You must set the solver name in `master.py` (the default version is selected).
- Produces several output files used for post-processing and geometry viewing.

  > **Note** Run for zero time steps if viewing the geometry (see step 4) is desired before running a full simulation.

### 3. Post-process — `source.py`, `post_processor.py`, and `plot.py`

- `source.py` takes the function submitted by the user to SPICE and some FDTD info to produce the incident wave as a numpy array. This is needed by `post_processor.py`. This is a custom script and only included in this example folder.
- `post_processor.py` takes the object output to generate realized gain and S parameter data as a `.csv` file.
- `plot.py` plots some of the `.csv` file data. As with the other SPICE examples, some of the parameters need a (purely) mathematical correction to the parameters of interest since the post processor didn't know the impedance of the SPICE circuit nodes. This is discussed in detail in [`non_Foster_recieving_monopole/`](../non_Foster_recieving_monopole) and noted here within the `.csv` output files here.
- Example Slurm batch scripts are included and can be adapted to your cluster environment.

 <p align="center">
  <img src="./S_parameter_compare.png" alt="Model geom" width="48%" />
  <img src="./Realized_gain_plot_compare.png" alt="Model geom" width="48%" />
</p> 

### 4. (Optional) View the geometry

To visualize the simulation geometry:

1. Run `fdtd_geometry_maker.py` to generate ParaView files. It will read the FDTD inputs file and the corresponding geometry binary to create the ParaView files.
2. Open the resulting **single** ParaView file directly in ParaView — it references an accompanying folder of associated files, so leave that folder in place and do not open its contents individually.
3. For an easier setup, load the included macro, `fdtd_macro.py`, into ParaView (**Macros** tab) to automatically configure common viewing filters.

<p align="center">
  <img src="./geometry_spice.png" alt="Model geom" width="50%" />
</p>

> **Note** This example utilizes a basic port type with a size that is 1x1x1 (1 full cell). The user can select sheets, blocks, or lines for the port shape and size.

## Performance reference

Approximate per-simulation runtimes measured on the author's hardware:

| Solver                       | Time per simulation |
|-------------------------------|---------------------|
| OpenACC (GPU)                 | ~1.5 minutes          |
| OpenMP (multi-threaded CPU)   | ~5 minutes            |
| Single-threaded (default)     | ~9.5 minutes          |

> **Note:** These timings depend heavily on hardware, problem size, and system load. Use them only as a rough point of reference, not a direct benchmark against other software. SPICE sources are intrinsically slower than the built-in FDTD sources but allow for much more flexibility.
