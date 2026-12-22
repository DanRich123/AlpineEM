# Multipole Debye slab check

A broadband normally incident pulse traverses 30 mm of dielectric in vacuum.
The check compares complex transmission for one- and three-pole Debye models
against the closed-form slab response from 0.5 to 6 GHz. A periodic transverse
cross section keeps the simulation small. The optional reference build checks
that the existing three-pole Drude case retains its time trace.

Build the standard CPU solver with GNU Fortran and run with Python and NumPy:

```sh
OMP_NUM_THREADS=2 python3 examples/debye_slab/check.py ./FDTD ./debye-slab-output \
  --reference ./FDTD-reference
```

The working directory contains every deck, solver log, and the analytical
comparison CSV. The deck provides three high-frequency permittivities,
three DC conductivities, and one to six poles. Each pole has three relative
permittivity increments and one relaxation time in seconds.

## Public laminate example

The separate `ro4350b-typical` slab illustrates how to use published laminate
data. It anchors the real through-thickness process permittivity at 3.48 at
10 GHz and matches the typical loss tangents 0.0031 at 2.5 GHz and 0.0037 at
10 GHz. The two relaxation times are fixed at 15 ps and 70 ps to make the
fit identifiable. The solver comparison checks transmission against the
analytic response of this fitted material. Values outside the published
anchors are predictions of the illustrative isotropic fit.
[Rogers RO4000 data sheet, page 3](https://www.rogerscorp.com/-/media/project/rogerscorp/documents/advanced-electronics-solutions/english/data-sheets/ro4000-laminates-ro4003c-and-ro4350b---data-sheet.pdf#page=3)
