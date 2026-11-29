#!/usr/bin/env python3
"""
contact.py - Residue-ligand contacts: who is actually touching the ligand.


Who's actually touching whom?

Run it:
    python contact.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python contact.py --help
"""
import argparse
import os

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Protein-ligand contact occupancy.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--ligand', required=True, metavar='NAME')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--cutoff', type=float, default=C.CUT_CONTACT,
                   help='contact distance in nm (default %(default)s)')
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='contact_out')
    a = p.parse_args()

    C.CUT_CONTACT = a.cutoff

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)
    traj = C.drop_first_frame(traj)          # one frame-0 rule for every series

    lig_res, name = C.find_ligand(top, a.ligand)
    lig = C.heavy(top, [at.index for r in lig_res for at in r.atoms])
    prot_h = C.heavy(top, top.select('protein'))

    count, table = C.do_contacts(traj, top, lig, prot_h)

    C.print_stats(count.astype(float), 'contacts/frame', scale=1.0, dt_ps=dt,
                  unit='contacts')
    print(f'  {len(table)} protein residues in contact at least once')
    if table:
        lo, hi = C.wilson_ci(int(table[0]['frames']), traj.n_frames)
        print(f'  top residue 95% CI on occupancy: {lo*100:.0f}-{hi*100:.0f}% (Wilson, autocorrelation ignored)')
    print(f'  cutoff {C.CUT_CONTACT} nm, heavy atoms only, minimum image')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/contact.csv', 'w') as f:
        f.write('residue,resnum,occupancy_pct,occupancy_lo95,occupancy_hi95,'
                'min_dist_nm,mean_close_dist_nm\n')
        for r in table:
            lo, hi = C.wilson_ci(int(r['frames']), traj.n_frames)
            f.write(f"{r['residue']},{r['resnum']},{r['occupancy']:.1f},"
                    f"{lo*100:.1f},{hi*100:.1f},"
                    f"{r['min_dist']:.4f},{r['mean_close']:.4f}\n")
    with open(f'{a.out}/contact_series.csv', 'w') as f:
        f.write('time_ns,contacts\n')
        for ti, v in zip(traj.time / 1000.0, count):
            f.write(f'{ti:.4f},{v}\n')

    show = table[:10]
    # Stacked, not side by side: a side-by-side pair in a wide canvas leaves
    # each panel wide and flat, which reads as squashed.
    _h = 3.4 + 0.34 * max(len(show), 5) + 1.3
    # Width tracks height so the finished figure is not strongly portrait; a
    # tall narrow canvas has to be shrunk hard when placed in a report page.
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(max(9.0, _h * 1.25), _h),
        facecolor=C.THEME['bg'])
    C.style(ax1); C.style(ax2)
    ax1.plot(traj.time / 1000.0, count, color=C.C['data'], lw=C.LW['md'])
    ax1.set_xlabel('time (ns)'); ax1.set_ylabel('contacts per frame')
    ax1.set_title('Contacts per frame')
    C.count_axis(ax1)                       # counts: 0 at the bottom, integer ticks
    if show:
        ax2.barh([r['residue'] for r in show][::-1],
                 [r['occupancy'] for r in show][::-1],
                 color=C.C['data'], height=0.7)
        ax2.set_xlim(0, 100)
        ax2.set_xticks([0, 25, 50, 75, 100])
        ax2.set_xlabel('occupancy (%)')
        ax2.set_title('')
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/contact.svg', a.size)


if __name__ == '__main__':
    main()