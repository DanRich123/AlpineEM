"""Compare the impedance of a rotated, wide basic port on two Yee grids."""

import argparse
import cmath
import csv
import math
from pathlib import Path
import subprocess


AXES = {"x": (1, 2, 0), "y": (0, 1, 2), "z": (2, 0, 1)}
FREQUENCIES = (5.7e9, 6.0e9, 6.3e9)


def row(values):
    return ",".join(map(str, values))


def write_deck(folder, axis, refinement, *, spice=False):
    """Rotate an in-plane dipole and its entire feed without moving either terminal."""
    size = 60 * refinement
    pitch = 0.001 / refinement
    steps = 1100 * refinement
    gap = 2 * refinement
    width = 2 * refinement
    length = 11 * refinement

    def rotate(values):
        return tuple(values[i] for i in AXES[axis])

    # The unrotated feed runs along y. Both arms lie on the same z-normal sheet.
    x, y, z = (29 * refinement + 1, 29 * refinement + 1, 30 * refinement + 1)
    normal = AXES[axis].index(2)
    sheet_axes = tuple(i for i in range(3) if i != normal)
    sheet_size = rotate((width, length, 0))

    def arm(start):
        position = rotate((x, start, z))
        return ("xyz"[normal], 1, position[normal],
                row(position[i] for i in sheet_axes),
                row(sheet_size[i] for i in sheet_axes))

    inputs = [
        row((size,) * 3), row((pitch,) * 3), steps, 1, "8E9", 1,
        "0,0,0,0,0,0", "none", "antenna", "0.001,0", 0 if spice else 1,
        0, "no", "no", "data.dat", 1, "sheet", 1, 0,
        "no", 0, 2, *arm(y - length), *arm(y + gap),
    ]
    port_location = row(rotate((x, y, z)))
    port_size = row(rotate((width, gap, 0)))
    if spice:
        inputs.extend((0, 1, "port.cir", "basic", axis, port_location, port_size,
                       0, "out", "iport", "cp", 4, "src", "ih", "ic", "clock"))
    else:
        inputs.extend((1, "basic", axis, 50, port_location, port_size, 0))
    (folder / "inputs.txt").write_text("\n".join(map(str, inputs)) + "\n")
    return steps, width + 1


def impedance(path, steps):
    lines = path.read_text().splitlines()
    dt = float(next(line for line in lines if line.strip().startswith("time step =")).split("=")[1])
    source = next(i for i, line in enumerate(lines) if "incident voltage wave at port" in line)
    received = next(i for i, line in enumerate(lines) if "recieved voltage at port" in line)
    reference = float(lines[received + 1])
    incident = list(map(float, lines[source + 1:source + 1 + steps]))
    total = list(map(float, lines[received + 2:received + 2 + steps]))
    if len(incident) != steps or len(total) != steps or not all(map(math.isfinite, incident + total)):
        raise ValueError(f"Invalid traces in {path}")
    result = []
    for frequency in FREQUENCIES:
        kernel = [cmath.exp(-2j * math.pi * frequency * dt * i) for i in range(steps)]
        incoming = sum(v * k for v, k in zip(incident, kernel))
        outgoing = sum((v - a) * k for a, v, k in zip(incident, total, kernel))
        gamma = outgoing / incoming
        result.append(reference * (1 + gamma) / (1 - gamma))
    return result


def run(solver, output):
    output.mkdir()
    results = {}
    with (output / "impedance.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("cell_mm", "axis", "transverse_samples", "frequency_hz",
                         "resistance_ohm", "reactance_ohm"))
        for refinement in (1, 2):
            results[refinement] = {}
            for axis in AXES:
                folder = output / f"{refinement}-{axis}"
                folder.mkdir()
                steps, samples = write_deck(folder, axis, refinement)
                with (folder / "solver.log").open("w") as log:
                    subprocess.run([solver, "inputs.txt"], cwd=folder, stdout=log,
                                   stderr=subprocess.STDOUT, check=True)
                spectrum = impedance(folder / "data.dat", steps)
                results[refinement][axis] = spectrum
                for frequency, z in zip(FREQUENCIES, spectrum):
                    writer.writerow((1/refinement, axis, samples, frequency, z.real, z.imag))
    return results


def check(results):
    for refinement, axes in results.items():
        for axis in ("x", "z"):
            for test, reference in zip(axes[axis], axes["y"]):
                if abs(test - reference) > 0.005 * abs(reference):
                    raise SystemExit(f"{axis}-port impedance differs from the rotated y case on grid {refinement}")
    # Same physical antenna and port on the two grids. An extra transverse
    # multiplier grows from 3 to 5 and depresses the fine-grid resistance.
    for axis in AXES:
        coarse, fine = (results[grid][axis][1].real for grid in (1, 2))
        if not 0.8 < fine / coarse < 1.2:
            raise SystemExit(f"{axis}-port 6 GHz resistance changes from {coarse:.2f} to {fine:.2f} ohms")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path, help="new directory for the run")
    parser.add_argument("--record-only", action="store_true", help="save results without assertions")
    args = parser.parse_args()
    results = run(args.solver.resolve(strict=True), args.output.resolve())
    if not args.record_only:
        check(results)


if __name__ == "__main__":
    main()
