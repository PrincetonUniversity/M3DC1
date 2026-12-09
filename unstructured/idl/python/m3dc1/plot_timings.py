from __future__ import annotations

from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np


def plot_timings(filename: str | Path = 'C1.h5', overplot: bool = False,
                 *, ax=None, xrange=None, yrange=None):
    """Plot per-step wall-clock timings from an M3D-C1 output file.

    The solve and output curves sum the same components as the IDL
    ``plot_timings`` routine. The optional particle and radiation curves are
    shown when present. The horizontal axis is the zero-based timing record
    index; times are in seconds. Returns the Matplotlib axes.

    Set ``overplot=True`` to draw on the current axes, or supply ``ax`` to
    select axes explicitly. ``xrange`` and ``yrange`` set the plot limits.
    """
    required = ('t_onestep', 't_ludefall', 't_sources', 't_aux',
                't_smoother', 't_mvm', 't_solve_b', 't_solve_v',
                't_solve_n', 't_solve_p', 't_output_cgm',
                't_output_hdf5', 't_output_reset')
    with h5py.File(filename, 'r') as h5:
        if 'timings' not in h5:
            raise KeyError(f'{filename}: no timings group')
        group = h5['timings']
        missing = [key for key in required if key not in group]
        if missing:
            raise KeyError(f'{filename}: missing timing datasets: {", ".join(missing)}')
        data = {key: np.asarray(group[key][...]).reshape(-1)
                for key in (*required, 't_kprad', 't_particle') if key in group}

    n = len(data['t_onestep'])
    if any(len(values) != n for values in data.values()):
        raise ValueError(f'{filename}: timing datasets have different lengths')
    if n == 0:
        raise ValueError(f'{filename}: timing datasets are empty')
    if ax is None:
        ax = plt.gca() if overplot else plt.subplots()[1]

    step = np.arange(n)
    curves = [
        ('Onestep', np.maximum(data['t_onestep'], 0), '-'),
        ('ludefall', data['t_ludefall'], '--'),
        ('sources', data['t_sources'], ':'),
        ('aux', data['t_aux'], ':'),
        ('smoother', data['t_smoother'], ':'),
        ('mat vec mult', data['t_mvm'], ':'),
        ('solve', sum(data[k] for k in ('t_solve_b', 't_solve_v',
                                        't_solve_n', 't_solve_p')), '--'),
        ('output', sum(data[k] for k in ('t_output_cgm', 't_output_hdf5',
                                         't_output_reset')), '--'),
    ]
    for key, label in (('t_kprad', 'kprad'), ('t_particle', 'particle')):
        if key in data:
            curves.append((label, data[key], '--'))
    for label, values, style in curves:
        ax.plot(step, values, linestyle=style, label=label)
    ax.set(title='Timings', xlabel='Time step (record index)', ylabel='Time (s)')
    if xrange is not None:
        ax.set_xlim(xrange)
    if yrange is not None:
        ax.set_ylim(yrange)
    ax.legend()
    return ax
