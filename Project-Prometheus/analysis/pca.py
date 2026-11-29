#!/usr/bin/env python3
"""
pca.py - Principal Component Analysis: the dominant collective motions.


Turning 100 ns of chaos into two pretty graphs.

Run it:
    python pca.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python pca.py --help
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='PCA on C-alpha coordinates.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--k', type=int, default=4, help='components to keep')
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='pca_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    r = C.do_pca(traj, ca, k=a.k)
    t = traj.time / 1000.0

    print(f"  PC1 explains {r['frac'][0] * 100:.1f}% of the sampled variance")
    print(f"  PC1-PC{len(r['frac'])} together: {r['frac'].sum() * 100:.1f}%")
    for i, (v, f) in enumerate(zip(r['vals'], r['frac']), 1):
        print(f'  PC{i}  eigenvalue {v:9.2f}  variance {f * 100:5.1f}%')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/pca_eigenvalues.csv', 'w') as f:
        f.write('component,eigenvalue,variance_pct,cumulative_pct\n')
        cum = 0.0
        for i, (v, fr) in enumerate(zip(r['vals'], r['frac']), 1):
            cum += fr * 100
            f.write(f'{i},{v:.4f},{fr * 100:.3f},{cum:.3f}\n')
    with open(f'{a.out}/pca_projection.csv', 'w') as f:
        f.write('time_ns,' + ','.join(f'PC{i+1}_nm' for i in
                                     range(len(r['vals']))) + '\n')
        for j, ti in enumerate(t):
            f.write(f'{ti:.4f},' + ','.join(f'{r["proj"][j, i]:.5f}'
                                            for i in range(len(r['vals']))) + '\n')

    # Stacked: side by side in a 13 inch canvas leaves each panel wide and
    # flat. Vertical gives both the same aspect ratio as a single-panel figure.
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 8.2),
                                   facecolor=C.THEME['bg'])
    C.style(ax1); C.style(ax2)
    idx = np.arange(1, len(r['frac']) + 1)
    ax1.bar(idx, r['frac'] * 100, color=C.C['data'], width=0.6)
    ax1.plot(idx, np.cumsum(r['frac']) * 100, color=C.C['wt'], lw=C.LW['main'],
             marker='o', ms=5, label='cumulative')
    ax1.set_xlabel('principal component')
    ax1.set_ylabel('% of variance')
    ax1.set_title('Variance explained')
    ax1.set_xticks(idx)
    ax1.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax1)

    # No legend here: the panel title already says PC1.
    ax2.plot(t, r['proj'][:, 0] * 10, color=C.C['data'], lw=C.LW['md'])
    ax2.axhline(0, ls='-', lw=C.LW['reference'], color=C.THEME['reference'])
    ax2.set_xlabel('time (ns)')
    ax2.set_ylabel(f'PC1 projection ({C.ANG})')
    ax2.set_title('PC1 projection')
    # Symmetric range about zero so the sign of the excursion is readable.
    _p0 = r['proj'][:, 0] * 10
    _lim = float(np.ceil(max(abs(_p0.min()), abs(_p0.max())) / 4.0) * 4.0)
    ax2.set_ylim(-_lim, _lim)
    ax2.yaxis.set_major_locator(MultipleLocator(4))
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/pca.svg', a.size)
    print('  ! this describes the SAMPLED frames only, not the true slow modes')


if __name__ == '__main__':
    main()