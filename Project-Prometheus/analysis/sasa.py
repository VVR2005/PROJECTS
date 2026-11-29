#!/usr/bin/env python3
"""
sasa.py - Solvent Accessible Surface Area: how much surface the solvent can reach.


How much of the protein is getting wet?

Run it:
    python sasa.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python sasa.py --help
"""
import argparse
import os

import numpy as np
import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Protein SASA.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--probe', type=float, default=C.SASA_PROBE,
                   help='probe radius in nm (default %(default)s = water)')
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='sasa_out')
    a = p.parse_args()

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    C.SASA_PROBE = a.probe
    sasa = C.do_sasa(traj, top)               # nm^2
    if sasa is None:
        raise SystemExit('SASA calculation failed; see the message above.')
    t = traj.time / 1000.0

    C.print_stats(sasa, 'SASA (nm^2)', scale=1.0, dt_ps=dt, unit='nm^2')
    print(f'  protein only, ligand excluded; probe radius {a.probe} nm')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/sasa.csv', 'w') as f:
        f.write('time_ns,sasa_nm2\n')
        for ti, v in zip(t, sasa):
            f.write(f'{ti:.4f},{v:.4f}\n')

    # Per-residue time-average, which is more readable than the total when you
    # want to know WHICH part of the protein is exposed.
    res = C.md.shrake_rupley(traj.atom_slice(top.select('protein')),
                             mode='residue', probe_radius=a.probe)
    mean_res = res.mean(axis=0)
    n_prot = int(sum(1 for r in top.residues if r.is_protein))
    with open(f'{a.out}/sasa_per_residue.csv', 'w') as f:
        f.write('resnum,resname,mean_sasa_nm2\n')
        prot_res = [r for r in top.residues if r.is_protein]
        for r, v in zip(prot_res[:len(mean_res)], mean_res):
            f.write(f'{r.resSeq},{r.name},{v:.4f}\n')

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 8.2),
                                   facecolor=C.THEME['bg'])
    C.style(ax1); C.style(ax2)
    ax1.plot(t, sasa, color=C.C['data'], lw=C.LW['md'])
    ax1.axhline(sasa.mean(), ls='--', lw=C.LW['reference'],
                color=C.THEME['reference'],
                label=f'mean {sasa.mean():.1f} nm$^2$')
    ax1.set_xlabel('time (ns)')
    ax1.set_ylabel('SASA (nm$^2$)')
    ax1.set_title('SASA')
    ax1.legend(fontsize=8, frameon=True, framealpha=0.9)
    C.style_legend(ax1)

    ax2.plot(range(1, len(mean_res) + 1), mean_res, color=C.C['data'],
             lw=C.LW['md'])
    # The x axis is a cumulative index, which only equals the residue number for
    # a single chain. Label it honestly for a multi-chain system.
    _nch = len({r.chain.index for r in top.residues if r.is_protein})
    ax2.set_xlabel('residue index' if _nch > 1 else 'residue number')
    ax2.set_ylabel('SASA (nm$^2$)')
    ax2.set_title('Mean SASA per residue')
    ax2.set_ylim(0, None)      # a surface area is never negative
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/sasa.svg', a.size)


if __name__ == '__main__':
    main()