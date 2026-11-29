#!/usr/bin/env python3
"""
rmsf.py - Root Mean Square Fluctuation: how much each residue wanders.


Which residues absolutely refuse to sit still?

Run it:
    python rmsf.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python rmsf.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Per-residue RMSF.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='rmsf_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)

    rows = C.do_rmsf(traj, top, ca)          # (resSeq, resName, chain, nm)
    vals = [r[3] for r in rows]

    C.print_stats(vals, f'RMSF ({C.ANG})')

    os.makedirs(a.out, exist_ok=True)
    # resnum is the PDB residue number, which RESTARTS AT 1 FOR EVERY CHAIN.
    # Plotting against it produces a sawtooth for a multi-chain system, because
    # the x axis jumps back at each chain boundary. So a cumulative index is
    # added and used for the plot, while the original resnum is kept in the CSV.
    with open(f'{a.out}/rmsf.csv', 'w') as f:
        f.write('index,resnum,resname,chain,rmsf_A\n')
        for i, (rn, name, ch, v) in enumerate(rows, 1):
            f.write(f'{i},{rn},{name},{ch},{v * 10:.4f}\n')

    n_chains = len({r[2] for r in rows})
    if n_chains > 1:
        print(f'  {n_chains} chains: residue numbers restart per chain, so the '
              f'figure uses a\n  cumulative index. The CSV keeps both columns.')
        # Confirm the numbering collision explicitly: which residue numbers
        # appear in more than one chain, and in which chains.
        from collections import defaultdict
        by_num = defaultdict(set)
        for rn, name, ch, v in rows:
            by_num[rn].add(ch)
        dups = {rn: chs for rn, chs in by_num.items() if len(chs) > 1}
        if dups:
            show = ', '.join(f'{rn}:{"/".join(sorted(c))}'
                             for rn, c in sorted(dups.items())[:8])
            more = '' if len(dups) <= 8 else f' (+{len(dups) - 8} more)'
            print(f'  ! {len(dups)} residue numbers occur in more than one chain '
                  f'({show}{more});\n    the report disambiguates them with the '
                  f'chain ID, e.g. C:GLY1')

    idx = list(range(1, len(rows) + 1))
    fig, ax = plt.subplots(figsize=(8, 4), facecolor=C.THEME['bg'])
    C.style(ax)
    ax.plot(idx, [r[3] * 10 for r in rows],
            color=C.C['data'], lw=C.LW['md'], marker='o', ms=2.5)
    ax.set_xlabel('residue index' if n_chains > 1 else 'residue number')
    ax.set_ylabel(f'RMSF ({C.ANG})')
    ax.set_ylim(0, None)       # magnitude: zero at the bottom
    ax.set_title('')
    # Chain boundaries drawn as a dashed grey line, NOT as a gridline: a solid
    # light line read as a second peak.
    start = 0
    for i in range(1, len(rows) + 1):
        if i == len(rows) or rows[i][2] != rows[start][2]:
            if i - start > 1:
                ax.axvline(i - 0.5, color=C.THEME['reference'], ls='--',
                           lw=C.LW['reference'], zorder=0)
            start = i
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/rmsf.svg', a.size)


if __name__ == '__main__':
    main()