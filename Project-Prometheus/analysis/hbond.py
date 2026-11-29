#!/usr/bin/env python3
"""
hbond.py - Hydrogen bonds between protein and ligand, and how persistent they are.


Who is the ligand talking to, and how serious is the relationship?

Run it:
    python hbond.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python hbond.py --help
"""
import argparse
import os
import sys

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Protein-ligand H-bond occupancy.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--ligand', required=True, metavar='NAME')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--hbond-dist', type=float, default=C.HB_DIST,
                   help='max H...A distance in nm (default %(default)s)')
    p.add_argument('--hbond-angle', type=float, default=C.HB_ANG,
                   help='min D-H...A angle in degrees (default %(default)s)')
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='hbond_out')
    a = p.parse_args()

    C.HB_DIST, C.HB_ANG = a.hbond_dist, a.hbond_angle

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    lig_res, name = C.find_ligand(top, a.ligand)
    lig = C.heavy(top, [at.index for r in lig_res for at in r.atoms])
    lig_all = [at.index for r in lig_res for at in r.atoms]
    prot = top.select('protein')

    n_prot_H = sum(1 for i in prot if top.atom(int(i)).element.symbol == 'H')
    lig_H = sum(1 for i in lig_all
                if top.atom(int(i)).element is not None
                and top.atom(int(i)).element.symbol == 'H')
    if not n_prot_H or not lig_H:
        missing = []
        if not n_prot_H:
            missing.append('protein has no hydrogens')
        if not lig_H:
            missing.append(f'ligand {name} has no hydrogens')
        sys.exit('H-bonds cannot be detected: ' + '; '.join(missing) + '.\n'
                 'Add explicit hydrogens to the topology, or run on an '
                 'all-atom trajectory. Reporting zero bonds here would be '
                 'meaningless.')

    count, table = C.do_hbonds(traj, top, lig, prot, lig_all=lig_all)

    C.print_stats(count.astype(float), 'H-bonds/frame', scale=1.0, dt_ps=dt,
                  unit='bonds')
    print(f'  {len(table)} distinct protein-ligand pairs detected')
    if table:
        lo, hi = C.wilson_ci(int(table[0]['frames']), traj.n_frames)
        print(f'  top pair 95% CI on occupancy: {lo*100:.0f}-{hi*100:.0f}% (Wilson, autocorrelation ignored)')
    print(f'  criterion: H...A <= {C.HB_DIST} nm and D-H...A >= {C.HB_ANG} deg')
    print(f'  protein hydrogens {n_prot_H}, ligand hydrogens {lig_H}')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/hbond.csv', 'w') as f:
        f.write('pair,donor,acceptor,protein,atom_p,ligand,atom_l,occupancy_pct,'
                'occupancy_lo95,occupancy_hi95,'
                'mean_dist_nm,mean_angle_deg,frames\n')
        for r in table:
            lo, hi = C.wilson_ci(int(r['frames']), traj.n_frames)
            f.write(f"{r['pair']},{r['donor']},{r['acceptor']},{r['protein']},"
                    f"{r['atom_p']},{r['ligand']},{r['atom_l']},"
                    f"{r['occupancy']:.1f},{lo * 100:.1f},{hi * 100:.1f},"
                    f"{r['dist']:.4f},{r['angle']:.1f},{r['frames']}\n")
    with open(f'{a.out}/hbond_series.csv', 'w') as f:
        f.write('time_ns,hbonds\n')
        for ti, v in zip(traj.time / 1000.0, count):
            f.write(f'{ti:.4f},{v}\n')

    show = table[:10]
    # Stacked, not side by side. A side-by-side pair in a wide canvas leaves
    # each panel wide and flat, which reads as squashed; stacking gives each
    # panel the same aspect ratio as a single-panel figure.
    _h = 3.4 + 0.34 * max(len(show), 5) + 1.3
    # Width tracks height so the finished figure is not strongly portrait; a
    # tall narrow canvas has to be shrunk hard when placed in a report page.
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(max(9.0, _h * 1.25), _h),
        facecolor=C.THEME['bg'])
    C.style(ax1); C.style(ax2)
    ax1.plot(traj.time / 1000.0, count, color=C.C['data'], lw=C.LW['md'])
    ax1.set_xlabel('time (ns)'); ax1.set_ylabel('H-bonds per frame')
    ax1.set_title('H-bonds per frame')
    C.count_axis(ax1)                       # counts: 0 at the bottom, integer ticks
    if show:
        # Label each bar donor -> acceptor with atom names. Labelling by residue
        # alone drew overlapping duplicate bars (the same residue can donate to
        # one ligand atom and accept from another).
        ax2.barh([h['pair'] for h in show][::-1],
                 [h['occupancy'] for h in show][::-1],
                 color=C.C['data'], height=0.7)
        ax2.set_xlim(0, 100)
        ax2.set_xticks([0, 25, 50, 75, 100])
        ax2.set_xlabel('occupancy (%)')
        ax2.set_title('')
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/hbond.svg', a.size)


if __name__ == '__main__':
    main()