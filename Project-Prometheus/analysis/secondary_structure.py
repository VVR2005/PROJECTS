#!/usr/bin/env python3
"""
secondary_structure.py - Helix and sheet content over time.


Alpha helix? Beta sheet? Coil? Protein having an identity crisis.

Run it:
    python secondary_structure.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python secondary_structure.py --help
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Secondary structure content.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='ss_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    H, E, method = C.do_dssp(traj, top)
    if H is None:
        raise SystemExit('Secondary structure unavailable for this topology.')

    t = traj.time / 1000.0
    n_res = H.shape[1]
    helix = H.mean(axis=1) * 100.0
    sheet = E.mean(axis=1) * 100.0

    print(f'  method: {method}')
    C.print_stats(helix, 'helix (%)', scale=1.0, dt_ps=dt, unit='pp')
    C.print_stats(sheet, 'sheet (%)', scale=1.0, dt_ps=dt, unit='pp')
    if method != 'DSSP':
        print('  ! phi/psi approximation, NOT DSSP. Do not report it as DSSP.')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/secondary_structure.csv', 'w') as f:
        f.write(f'# method: {method}\n')
        f.write('time_ns,helix_pct,sheet_pct\n')
        for ti, h, e in zip(t, helix, sheet):
            f.write(f'{ti:.4f},{h:.2f},{e:.2f}\n')

    # Which residues are helical on average, and for how long.
    h_mean = H.mean(axis=0)
    s_mean = E.mean(axis=0)
    prot_res = [r for r in top.residues if r.is_protein]
    with open(f'{a.out}/per_residue_ss.csv', 'w') as f:
        f.write(f'# method: {method}\n')
        f.write('resnum,resname,helix_frac,sheet_frac\n')
        for r, hh, ss in zip(prot_res[:n_res], h_mean, s_mean):
            f.write(f'{r.resSeq},{r.name},{hh:.3f},{ss:.3f}\n')

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 8.2),
                                   facecolor=C.THEME['bg'])
    C.style(ax1); C.style(ax2)
    # Two categories, two colours: helix vs sheet. This is the one figure where
    # a second data colour is justified, since the two series must be
    # distinguishable from each other and from every other figure's data colour.
    ax1.plot(t, helix, color=C.C['data'], lw=C.LW['md'], label='helix')
    ax1.plot(t, sheet, color=C.C['sheet'], lw=C.LW['md'], label='sheet')
    ax1.set_xlabel('time (ns)')
    ax1.set_ylabel('% of residues')
    # A percentage axis starts at 0. Cropping it to the 24-44 range the data
    # happens to occupy would make a small change look like a large one.
    ax1.set_ylim(0, 100)
    ax1.set_title('Secondary structure')
    ax1.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax1)

    # Fractional occupancy per residue is a 0-100 value per residue, not a
    # continuous signal. Connecting them with lines draws vertical stripes
    # between residues that flip between frames, so use unconnected markers.
    x = range(1, n_res + 1)
    ax2.plot(x, h_mean * 100, ls='none', marker='o', ms=4,
             markeredgecolor='white', markeredgewidth=0.3,
             color=C.C['data'], label='helix')
    ax2.plot(x, s_mean * 100, ls='none', marker='s', ms=4,
             markeredgecolor='white', markeredgewidth=0.3,
             color=C.C['sheet'], label='sheet')
    # 0-100 is already the clean range here; headroom would not add information.
    ax2.set_ylim(0, 100)
    # Cumulative index, which only equals the residue number for one chain.
    _nch = len({r.chain.index for r in top.residues if r.is_protein})
    ax2.set_xlabel('residue index' if _nch > 1 else 'residue number')
    ax2.set_ylabel('% of frames')
    ax2.set_title('Per-residue secondary structure')
    ax2.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax2)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/secondary_structure.svg', a.size)


if __name__ == '__main__':
    main()