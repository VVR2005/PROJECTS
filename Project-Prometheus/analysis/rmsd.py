#!/usr/bin/env python3
"""
rmsd.py - Root Mean Square Deviation: how far the protein moves from a reference.


Did the protein move, or is it just pretending to be stable?

Run it:
    python rmsd.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python rmsd.py --help
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='RMSD analysis.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0, help='discard this FRACTION')
    p.add_argument('--stride', type=int, default=1, help='keep every Nth frame')
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='rmsd_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)

    rmsd = C.do_rmsd(traj, ca)                 # nm
    t = traj.time / 1000.0
    # Frame 0 is the superposition reference, so it is 0.00 A by construction.
    # It is dropped here so the printed stats, the legend and the CSV all
    # describe the same 99 measurements the report table uses.
    rmsd_A = C.drop_reference_frame(rmsd * 10)
    t = t[-rmsd_A.size:]

    # print_stats applies the nm -> A scale, so hand it the raw series.
    C.print_stats(C.drop_reference_frame(rmsd), f'RMSD ({C.ANG})', dt_ps=dt)
    print('  p is autocorrelation-corrected; p>0.05 means no drift was '
          'DETECTED, not that the run is stationary')

    os.makedirs(a.out, exist_ok=True)
    # An explicit format is required: savetxt defaults to %.18e, which turns a
    # time axis of 1.012 ns into 1.011999964714050293e+00. That noise comes from
    # the float32 precision of the trajectory time field, not from the data.
    np.savetxt(f'{a.out}/rmsd.csv', np.column_stack([t, rmsd_A]),
               delimiter=',', fmt='%.6f,%.4f',
               header='time_ns,rmsd_A', comments='')

    fig, ax = plt.subplots(figsize=(7.5, 4), facecolor=C.THEME['bg'])
    C.style(ax)
    scale = float(max(abs(rmsd_A.min()), abs(rmsd_A.max())))
    mean, sd = float(rmsd_A.mean()), float(rmsd_A.std(ddof=1))
    ax.plot(t, rmsd_A, color=C.C['data'], lw=C.LW['md'])
    ax.axhline(mean, ls='--', lw=C.LW['reference'], color=C.THEME['reference'],
               label=f'mean {C.fmt_value(mean, scale)} {C.ANG}, '
                     f'SD {C.fmt_value(sd, scale)} {C.ANG}')
    ax.set_xlabel('time (ns)')
    ax.set_ylabel(f'RMSD ({C.ANG})')
    ax.set_title('')
    ax.set_ylim(0, None)       # magnitude: zero at the bottom
    ax.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/rmsd.svg', a.size)


if __name__ == '__main__':
    main()