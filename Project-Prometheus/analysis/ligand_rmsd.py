#!/usr/bin/env python3
"""
ligand_rmsd.py - Ligand RMSD in the protein's frame: did it stay in the pocket?


Did the ligand stay in the pocket, or go sightseeing?

Run it:
    python ligand_rmsd.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python ligand_rmsd.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Ligand RMSD in the protein frame.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--ligand', required=True, metavar='NAME',
                   help='ligand residue name, e.g. UNL or LIG')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='ligand_rmsd_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)

    lig_res, name = C.find_ligand(top, a.ligand)
    lig = C.heavy(top, [at.index for r in lig_res for at in r.atoms])

    x = C.do_ligand_rmsd(traj, lig)          # nm
    t = traj.time / 1000.0
    x_A = C.drop_reference_frame(x * 10)
    t = t[-x_A.size:]

    C.print_stats(C.drop_reference_frame(x), f'ligand RMSD ({C.ANG})', dt_ps=dt)

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/ligand_rmsd.csv', 'w') as f:
        f.write('time_ns,ligand_rmsd_A\n')
        for ti, v in zip(t, x_A):
            f.write(f'{ti:.4f},{v:.4f}\n')

    scale = float(max(abs(x_A.min()), abs(x_A.max())))
    mean = float(x_A.mean())
    fig, ax = plt.subplots(figsize=(7.5, 4), facecolor=C.THEME['bg'])
    C.style(ax)
    ax.plot(t, x_A, color=C.C['data'], lw=C.LW['md'])
    ax.axhline(mean, ls='--', lw=C.LW['reference'], color=C.THEME['reference'],
               label=f'mean {C.fmt_value(mean, scale)} {C.ANG}')
    ax.set_xlabel('time (ns)')
    ax.set_ylabel(f'RMSD ({C.ANG})')
    ax.set_ylim(0, None)       # a magnitude: zero at the bottom
    ax.set_title('')
    ax.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/ligand_rmsd.svg', a.size)


if __name__ == '__main__':
    main()