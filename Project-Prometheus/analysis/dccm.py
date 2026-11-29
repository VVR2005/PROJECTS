#!/usr/bin/env python3
"""
dccm.py - Dynamic Cross-Correlation Matrix: who moves with whom.


Molecular gossip: who's moving with whom?

Run it:
    python dccm.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python dccm.py --help
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Dynamic cross-correlation matrix.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='dccm_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    M = C.do_dccm(traj, ca)                   # (n_res, n_res), -1..1
    n = M.shape[0]
    off = M[~np.eye(n, dtype=bool)]

    print(f'  off-diagonal correlation: mean {off.mean():+.3f}, '
          f'min {off.min():+.3f}, max {off.max():+.3f}')
    strong_pos = int((off > 0.5).sum())
    strong_neg = int((off < -0.3).sum())
    print(f'  pairs > +0.5: {strong_pos} of {off.size}')
    print(f'  pairs < -0.3: {strong_neg} of {off.size}')

    os.makedirs(a.out, exist_ok=True)
    prot_res = [r for r in top.residues if r.is_protein]
    with open(f'{a.out}/dccm.csv', 'w') as f:
        f.write('resnum_i,resnum_j,correlation\n')
        for i in range(n):
            for j in range(i + 1, n):
                f.write(f'{prot_res[i].resSeq},{prot_res[j].resSeq},{M[i, j]:.5f}\n')

    fig, ax = plt.subplots(figsize=(6.5, 5.8), facecolor=C.THEME['bg'])
    C.style(ax)
    im = ax.imshow(M, cmap='RdBu_r', vmin=-1, vmax=1, origin='lower',
                   interpolation='nearest')
    ax.set_xlabel('residue index')
    ax.set_ylabel('residue index')
    ax.set_title('')
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.046)
    cb.set_label('correlation', color=C.THEME['axis'], fontsize=9)
    cb.ax.tick_params(colors=C.THEME['tick'], labelsize=9)
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/dccm.svg', a.size)
    print('  ! reflects the sampled frames only; short runs give noisy matrices')


if __name__ == '__main__':
    main()