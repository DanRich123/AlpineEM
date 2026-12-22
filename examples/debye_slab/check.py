"""Compare AlpineEM Debye slabs with the analytical vacuum–slab–vacuum solution."""

import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

C = 299792458.0
PITCH = 0.25e-3
SLAB_CELLS = 120
STEPS = 10240
FREQUENCY_HZ = np.linspace(0.5e9, 6.0e9, 111)
# Synthetic values chosen to exercise distinct poles. No material fit is used.
ONE_POLE = (2.8, [(0.09, 40e-12)])
THREE_POLE = (3.1, [(0.015, 250e-12), (0.027, 75e-12), (0.043, 15e-12)])


def ro4350b_typical():
    """Illustrative isotropic fit from the published through-thickness data."""
    tau = np.array([15e-12, 70e-12])
    ghz = np.array([2.5, 10.0])
    target = np.array([0.0031, 0.0037])
    process_dk = 3.48
    kernels = 1/(1+2j*np.pi*ghz[:, None]*1e9*tau)
    delta = np.linalg.solve(-kernels.imag-target[:, None]*(kernels.real-kernels[-1].real),
                            target*process_dk)
    epsilon_inf = process_dk-delta@kernels[-1].real
    return epsilon_inf, list(zip(delta, tau))


def solve(solver, work, material=None, drude=False):
    work.mkdir()
    rows = ['480,4,4', '0.00025,0.00025,0.00025', str(STEPS), '1', '8e9', '2',
            '0,0,1,1,1,1', 'none', 'plane wave', '1,0', '90,0,0', '0', 'no', 'no',
            'data.dat', str(int(material is not None or drude))]
    if material:
        epsilon, poles = material
        rows.extend(('volume', 'debye', '1', ','.join([str(epsilon)]*3), '0,0,0', str(len(poles))))
        for delta, tau in poles:
            rows.extend((','.join([str(delta)]*3), str(tau)))
    if drude:
        rows.extend(('volume', 'plasma', '1', '3,3,3', '0.1,0.1,0.1', '3',
                     '30e9,30e9,30e9', '10e9,10e9,10e9', '40e9,40e9,40e9',
                     '5e9,5e9,5e9', '35e9,35e9,35e9', '20e9,20e9,20e9'))
    rows.extend(('no', str(int(material is not None or drude))))
    if material or drude:
        rows.extend(('block', '1', '170,1,1', f'{SLAB_CELLS},4,4'))
    rows.extend(('0', '0', '0'))
    (work/'inputs.txt').write_text('\n'.join(rows)+'\n')
    with (work/'run.log').open('w') as log:
        subprocess.run([solver, 'inputs.txt'], cwd=work, check=True, stdout=log,
                       stderr=subprocess.STDOUT)
    lines = (work/'data.dat').read_text().splitlines()
    dt = float(lines[4].split('=')[1])
    start = lines.index(next(line for line in lines if line.strip() == 'transmitted wave for PBC:'))+1
    field = np.asarray(lines[start:start+STEPS], dtype=float)
    if len(field) != STEPS or not np.isfinite(field).all():
        raise ValueError(f'Invalid transmission record in {work}')
    return dt, field


def analytic(epsilon, poles, omega):
    er = epsilon + sum(delta/(1+1j*omega*tau) for delta,tau in poles)
    index = np.sqrt(er)
    reflection = (index-1)/(index+1)
    phase = omega*PITCH*SLAB_CELLS/C
    return (1-reflection**2)*np.exp(-1j*phase*(index-1))/(1-reflection**2*np.exp(-2j*phase*index))


def check(solver, work, reference):
    work.mkdir()
    dt, vacuum = solve(solver, work/'vacuum')
    omega = 2*np.pi*FREQUENCY_HZ
    kernel = np.exp(-1j*omega[:,None]*dt*np.arange(STEPS))
    incident = kernel@vacuum
    with (work/'validation.csv').open('w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(('case','poles','frequency_hz','magnitude_error_db','phase_error_deg'))
        for case, material in (('synthetic-one-pole', ONE_POLE), ('synthetic-three-pole', THREE_POLE),
                               ('ro4350b-typical', ro4350b_typical())):
            step, field = solve(solver, work/case, material)
            np.testing.assert_equal(step, dt)
            ratio = ((kernel@field)/incident)/analytic(*material, omega)
            magnitude = 20*np.log10(abs(ratio))
            angle = np.angle(ratio, deg=True)
            writer.writerows((case,len(material[1]),f,m,p) for f,m,p in zip(FREQUENCY_HZ,magnitude,angle))
            maximum = np.max(abs(magnitude)), np.max(abs(angle))
            print(f'{case}: {maximum[0]:.6g} dB, {maximum[1]:.6g} degrees')
            if not (maximum[0] < .02 and maximum[1] < .2):
                raise ValueError('Debye slab differs from the analytical response')
    if reference:
        got = solve(solver, work/'drude-patched', drude=True)
        expected = solve(reference, work/'drude-upstream', drude=True)
        np.testing.assert_equal(got[0], expected[0])
        np.testing.assert_allclose(got[1], expected[1], atol=1e-7, rtol=0)
        print(f'Drude maximum trace change: {np.max(abs(got[1]-expected[1])):.6g} V/m')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--reference', type=Path, help='optional unmodified solver for the Drude check')
    args = parser.parse_args()
    check(args.solver.resolve(strict=True), args.work, args.reference.resolve(strict=True) if args.reference else None)
