#!/usr/bin/env python3
"""
energy_trace.py - Temperature and energy from the simulation log.


Is the simulation stable, or about to ruin my evening?

Run it:
    python energy_trace.py <trajectory> <topology> [options]

The order matters: trajectory first, topology second. If the two
look swapped the script says so instead of failing obscurely.

Full option list:  python energy_trace.py --help
"""
import argparse
import os
import sys

import matplotlib.pyplot as plt

import mdcore as C


def main():
    p = argparse.ArgumentParser(description='Simulation energy/temperature trace.')
    p.add_argument('trajectory')
    p.add_argument('topology')
    p.add_argument('--trace', default=None,
                   help='log file (default: binding_trace.csv beside the trajectory)')
    p.add_argument('--skip', type=float, default=0.0)
    p.add_argument('--stride', type=int, default=1)
    p.add_argument('--size', default='double', choices=list(C.FIGSIZE),
                   help='journal figure width (default: %(default)s)')
    p.add_argument('--out', default='trace_out')
    a = p.parse_args()

    path = a.trace or os.path.join(os.path.dirname(os.path.abspath(a.trajectory)),
                                   'binding_trace.csv')
    explicit = a.trace is not None
    if not os.path.exists(path):
        if explicit:
            sys.exit(f'--trace was given but not found: {path}')
        # binding_trace.csv is a simulation-side output. When this analysis is
        # run on a trajectory that does not ship one, it simply does not apply:
        # say so and stop, rather than counting as a failure.
        print(f'\n  SKIPPED: no binding_trace.csv beside the trajectory '
              f'(looked for {path}).')
        print('  Pass --trace PATH if the log is somewhere else.')
        return

    top, traj, dt = C.load(a.trajectory, a.topology, a.skip, a.stride)
    traj, ca = C.prepare(traj, top)

    tr = C.read_trace(path, dt)
    if not tr:
        sys.exit(f'{path} was found but no numeric columns could be read.')
    print(f'\ntrace: {path}')
    print(f'  columns: {", ".join(sorted(tr))}')

    os.makedirs(a.out, exist_ok=True)
    with open(f'{a.out}/trace.csv', 'w') as f:
        cols = sorted(tr)
        n = min(len(v) for v in tr.values())
        f.write(','.join(cols) + '\n')
        for i in range(n):
            f.write(','.join(f'{tr[c][i]:.5f}' for c in cols) + '\n')

    # What to plot, in reading order, with a label for each.
    panels = [(k, k.replace('_', ' ')) for k in
              ('temp_k', 'pot_energy', 'volume_nm3', 'step') if k in tr]
    for k, _ in panels:
        if k == 'temp_k':
            panels[panels.index((k, k.replace('_', ' ')))] = \
                (k, 'temperature (K)')

    fig, axes = plt.subplots(len(panels), 1, figsize=(9, 2.6 * len(panels)),
                             facecolor=C.THEME['bg'], squeeze=False, sharex=True)
    for ax, (key, label) in zip(axes.ravel(), panels):
        C.style(ax)
        v = tr[key]
        x = tr.get('time_ns', range(len(v))) if len(tr.get('time_ns', [])) == len(v) \
            else range(len(v))
        ax.plot(x, v, color=C.C['mut1'], lw=C.LW['md'])
        ax.set_ylabel(label)
        if key == 'temp_k':
            ax.axhline(v.mean(), ls='--', lw=C.LW['reference'],
                       color=C.THEME['reference'],
                       label=f'mean {v.mean():.1f} K, SD {v.std(ddof=1):.1f} K')
            ax.legend(frameon=True, framealpha=0.9)
            C.style_legend(ax)
        if key == 'pot_energy':
            # A drifting potential energy is worth seeing clearly.
            ax.set_xlabel('step' if len(tr.get('time_ns', [])) != len(v)
                          else 'time (ns)')
        else:
            ax.set_xlabel('')
    axes.ravel()[0].set_title('Simulation trace (temperature, energy, volume)')
    fig.tight_layout()
    C.save_svg(fig, f'{a.out}/trace.svg', a.size)
    print('  check temperature and potential energy before trusting '
          'structural results')


if __name__ == '__main__':
    main()