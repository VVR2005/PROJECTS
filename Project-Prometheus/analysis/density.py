#!/usr/bin/env python3
"""
density.py - Box density, a sanity check on the simulation setup.


Where do the molecules go when nobody is watching?

Run it:
    python density.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python density.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Simulation box density.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='density_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    if traj.unitcell_lengths is None:
        raise SystemExit('This trajectory has no unit cell, so density is '
                         'undefined. Use xtc, trr, h5 or netcdf.')
    dens = C.do_density(traj, top)             # g/cm^3
    t = traj.time / 1000.0

    n_wat = sum(1 for r in top.residues if r.name in C.WATER)
    C.print_stats(dens, 'density (g/cm3)', scale=1.0, dt_ps=dt, unit='g/cm3')
    print('  reference: experimental water 0.997 g/cm3 at 25 C. Water models')
    print('  differ from this and from each other, so compare against your own.')

    if n_wat == 0:
        print('  ! topology contains no water. If the box was sized for a '
              'solvated system but\n    the solvent is missing from the '
              'topology, this number is meaningless.')
    elif dens.mean() < 0.90:
        print(f'  ! mean density {dens.mean():.3f} g/cm3 is below any normal '
              f'water model. The box is\n    probably under-solvated, or the '
              f'topology is missing atoms. Check the setup\n    before '
              f'interpreting other results.')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/density.csv', 'w') as f:
        f.write('time_ns,density_g_cm3,volume_nm3\n')
        for ti, d, v in zip(t, dens, traj.unitcell_volumes):
            f.write(f'{ti:.4f},{d:.5f},{v:.4f}\n')

    fig, ax = plt.subplots(figsize=(7.5, 4), facecolor=C.THEME['bg'])
    C.style(ax)
    ax.plot(t, dens, color=C.C['mut2'], lw=C.LW['md'])
    ax.axhline(dens.mean(), ls='--', lw=C.LW['reference'],
               color=C.THEME['reference'], label=f'mean {dens.mean():.3f}')
    ax.axhline(0.997, ls=':', lw=C.LW['reference'],
               color=C.THEME['reference'],
               label='experimental water 0.997 (25 C)')
    ax.set_xlabel('time (ns)')
    ax.set_ylabel('density (g/cm$^3$)')
    # No fixed range: round_ylim/locator handle a clean data-driven scale.
    ax.yaxis.set_major_locator(MultipleLocator(0.002))
    ax.set_title('')
    ax.legend(frameon=True, framealpha=0.9)
    C.style_legend(ax)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/density.svg', a.size)


if __name__ == '__main__':
    main()