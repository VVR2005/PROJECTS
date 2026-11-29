#!/usr/bin/env python3
"""
rg.py - Radius of gyration: how compact or expanded the protein is.


Is the protein staying compact, or slowly giving up?

Run it:
    python rg.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python rg.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Radius of gyration.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='rg_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    rg = C.do_rg(traj, top)                  # nm
    t = traj.time / 1000.0

    C.print_stats(rg, f'Rg ({C.ANG})', dt_ps=dt)
    print('  mass-weighted over all protein atoms (GROMACS convention)')

    os.makedirs(a.out, exist_ok=True)
    rg_A = rg * 10
    with open(f'{a.out}/rg.csv', 'w') as f:
        f.write('time_ns,rg_A\n')
        for ti, v in zip(t, rg_A):
            f.write(f'{ti:.4f},{v:.4f}\n')

    fig, ax = plt.subplots(figsize=(7.5, 4), facecolor=C.THEME['bg'])
    C.style(ax)
    ax.plot(t, rg_A, color=C.C['data'], lw=C.LW['md'])
    ax.axhline(rg_A.mean(), ls='--', lw=C.LW['reference'], color=C.THEME['reference'],
               label=f'mean {rg_A.mean():.2f} {C.ANG}')
    ax.set_xlabel('time (ns)')
    ax.set_ylabel(f'Rg ({C.ANG})')
    # no fixed range: round_ylim snaps to a clean, data-driven scale
    ax.set_title('')
    ax.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/rg.svg', a.size)


if __name__ == '__main__':
    main()