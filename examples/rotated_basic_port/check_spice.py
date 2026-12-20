"""Validate SPICE-linked basic-port current and capacitance on rotated dipoles."""

import argparse
import cmath
import csv
import math
from pathlib import Path
import subprocess

from check import AXES, FREQUENCIES, write_deck

EPSILON_0 = 8.85418782e-12
REFERENCE = 50


def write_netlist(folder):
    (folder / "port.cir").write_text("""Rotated basic differential port
Iport 0 hbranch PWL(0 0)
Vh hbranch out 0
Hh ih 0 Vh 1
Vc out cbranch 0
Cp cbranch 0 1
Hc ic 0 Vc 1
Bdrive src 0 V = 0.001 * exp(-0.5 * ((time - 100p)/20p)^2)
Rsource src out 50
Btime clock 0 V = 1e12 * time
.options reltol=1e-5 abstol=1e-13
.tran 0.1p 5n 0 0.2p
.end
""")


def traces(path, steps):
    lines = path.read_text().splitlines()
    dt = float(next(line for line in lines if line.strip().startswith("time step =")).split("=")[1])
    values = []
    for port in range(1, 6):
        start = next(i for i, line in enumerate(lines)
                     if "recieved voltage at spice port " in line and
                     int(line.split()[-3]) == port)
        trace = list(map(float, lines[start + 2:start + 2 + steps]))
        if len(trace) != steps or not all(map(math.isfinite, trace)):
            raise ValueError(f"Incomplete circuit output for port {port} in {path}")
        values.append(trace)
    voltage, source, magnetic_current, capacitor_current, times = values
    times = [t*1e-12 for t in times]
    # If ngspice consumes the final breakpoint early, its last resume can
    # advance to the end of the netlist's transient, outside the FDTD window.
    last = steps - (times[-1] > (steps + 1.1)*dt)
    times = times[:last]
    if (any(b <= a for a, b in zip(times, times[1:])) or
            max(abs(t - dt*i) for i, t in enumerate(times, start=1)) > 1.1*dt):
        raise ValueError("The exported SPICE time trace is misaligned with the Yee time steps")
    return times, voltage[:last], source[:last], magnetic_current[:last], capacitor_current[:last]


def response(path, steps):
    times, *values = traces(path, steps)
    for frequency in FREQUENCIES:
        omega = 2*math.pi*frequency
        weights = [cmath.exp(-1j*omega*t) for t in times]
        for i in range(len(times)):
            before = max(0, i - 1)
            after = min(len(times) - 1, i + 1)
            weights[i] *= (times[after] - times[before])/2
        v, source, ih, ic = (sum(k*x for k, x in zip(weights, trace)) for trace in values)
        feed = (source - v)/REFERENCE
        residual = abs(feed + ih - ic) / max(abs(feed), abs(ih), abs(ic))
        if residual > 0.003:
            raise ValueError(f"Circuit currents do not balance at {frequency:g} Hz in {path}")
        yield v/feed, -ih/v, residual


def run(solver, output, axes):
    output.mkdir()
    cases = {}
    with (output / "spice-response.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("axis", "cell_mm", "transverse_samples", "gap_cells",
                         "frequency_hz", "resistance_ohm", "reactance_ohm", "magnetic_g_s",
                         "magnetic_b_s", "configured_cap_f", "expected_cap_f", "kcl_residual"))
        for refinement in (1, 2):
            for axis in axes:
                folder = output / f"{refinement}-{axis}"
                folder.mkdir()
                steps, samples = write_deck(folder, axis, refinement, spice=True)
                write_netlist(folder)
                with (folder / "solver.log").open("w") as log:
                    subprocess.run([solver, "inputs.txt"], cwd=folder, stdout=log,
                                   stderr=subprocess.STDOUT, check=True)
                pitch_m = 1e-3/refinement
                gap_cells = 2*refinement
                expected = EPSILON_0*samples*pitch_m**2/(gap_cells*pitch_m)
                points = list(response(folder / "data.dat", steps))
                cap_prefix = "SPICE basic port 1 capacitance (F):"
                cap = next((float(line.split(":")[-1]) for line in
                            (folder / "solver.log").read_text().splitlines()
                            if line.startswith(cap_prefix)), float("nan"))
                cases[refinement, axis] = (expected, cap, points)
                for frequency, (z, yh, residual) in zip(FREQUENCIES, points):
                    writer.writerow((axis, pitch_m*1e3, samples, gap_cells, frequency, z.real,
                                     z.imag, yh.real, yh.imag, cap, expected, residual))
    return cases


def check(cases):
    for (grid, axis), (expected, cap, points) in cases.items():
        if not math.isclose(cap, expected, rel_tol=1e-5):
            raise SystemExit(f"SPICE {axis}-port capacitance differs from epsilon*A/gap on grid {grid}")
        reference = cases[grid, "y"][2]
        for (z, _, _), (z_y, _, _) in zip(points, reference):
            if abs(z - z_y) > 0.005*abs(z_y):
                raise SystemExit(f"SPICE {axis}-port response differs from y on grid {grid}")
    for axis in AXES:
        conductance = [cases[grid, axis][2][1][1].real for grid in (1, 2)]
        if not 0.8 < conductance[1]/conductance[0] < 1.2:
            raise SystemExit(f"SPICE {axis}-port conductance fails the grid-refinement check")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path, help="new directory for the run")
    parser.add_argument("--record-only", action="store_true", help="archive an unpatched solver")
    parser.add_argument("--axis", choices=AXES, help="run one direction in record-only mode")
    args = parser.parse_args()
    if args.axis and not args.record_only:
        parser.error("--axis requires --record-only")
    cases = run(args.solver.resolve(strict=True), args.output.resolve(),
                (args.axis,) if args.axis else AXES)
    if not args.record_only:
        check(cases)


if __name__ == "__main__":
    main()
