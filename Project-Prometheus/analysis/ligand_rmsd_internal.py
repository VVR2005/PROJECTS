#!/usr/bin/env python3
"""
ligand_rmsd_internal.py - Ligand shape change with translation and rotation removed.


The ligand moved. But did it change its personality?

Run it:
    python ligand_rmsd_internal.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python ligand_rmsd_internal.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Ligand internal RMSD.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--ligand', required=True, metavar='NAME')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='ligand_internal_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    # prepare() fits the PROTEIN, which is what we want here too: the protein
    # must be static in the frame, otherwise its motion leaks into the ligand.
    traj, ca = C.prepare(traj, top)

    lig_res, name = C.find_ligand(top, a.ligand)
    lig = C.heavy(top, [at.index for r in lig_res for at in r.atoms])
    if len(lig) < 3:
        raise SystemExit('Need at least 3 ligand heavy atoms to fit a rigid body.')

    # Superpose each frame's ligand onto frame 0's ligand, then measure what
    # the fit could not remove.
    x = C.md.rmsd(traj, traj, frame=0, atom_indices=lig)   # nm
    t = traj.time / 1000.0
    x_A = C.drop_reference_frame(x * 10)
    t = t[-x_A.size:]

    C.print_stats(C.drop_reference_frame(x), f'internal RMSD ({C.ANG})', dt_ps=dt)

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/ligand_internal_rmsd.csv', 'w') as f:
        f.write('time_ns,internal_rmsd_A\n')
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
    # Start at zero so the reader sees the magnitude against a real baseline;
    # an autoscaled y-axis turns frame-to-frame noise into apparent structure.
    ax.set_ylim(0, float(x_A.max()) * 1.08)
    ax.set_title('')
    ax.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/ligand_internal_rmsd.svg', a.size)


if __name__ == '__main__':
    main()