"""Compact tracking and calibration panels at epsilon=0.05, three scenarios."""

import csv
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat


ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'results' / 'runs'
OUT = ROOT / 'figures_out'
OUT.mkdir(exist_ok=True)

tracking_weights = [100, 200, 400, 800, 1600, 3200]
calibration_weights = tracking_weights.copy()
scenarios = [1, 2, 3]


def tracking_job(theta, scenario):
    job = f's{scenario:02d}_e050_DDU_k100_BON.mat'
    return loadmat(RUNS / f'BPA_TH7_P20_TH{theta:07d}' / 'jobs' / job, simplify_cells=True)


trajectory = tracking_job(1600, 1)['traj']
months = (np.datetime64('2023-10-01T00') + np.arange(8760).astype('timedelta64[h]'))
months = months.astype('datetime64[M]').astype(str)
month_number = np.array([int(month[-2:]) for month in months])


def monthly_mean(storage):
    assert storage.shape == (8760, 4)
    return np.array([storage[month_number == month].mean(axis=0) * 1.23348
                     for month in range(1, 13)])


floor = monthly_mean(trajectory['qLow'])
reference = monthly_mean(trajectory['ref'])
storage = []
for theta in tracking_weights:
    trajectories = []
    for scenario in scenarios:
        job = tracking_job(theta, scenario)
        assert np.array_equal(job['traj']['qLow'], trajectory['qLow'])
        assert np.array_equal(job['traj']['ref'], trajectory['ref'])
        trajectories.append(job['small']['V'])
    storage.append(monthly_mean(np.mean(trajectories, axis=0)))

calibration = []
for theta in calibration_weights:
    tag = f'BPA_TH7_P20_TH{theta:07d}'
    with (RUNS / tag / f'summary_{tag}.csv').open() as f:
        rows = [row for row in csv.DictReader(f)
                if row['policy'] == 'DDU' and row['method'] == 'BON'
                and abs(float(row['eps']) - 0.05) < 1e-10 and int(row['scen']) in scenarios]
    assert sorted(int(row['scen']) for row in rows) == scenarios, tag
    assert all(int(row['hours']) == 8760 for row in rows), tag
    calibration.append(mean((float(row['revenue_sched_usd'])
                             - float(row['curtail_MWh']) * float(row['price_mean'])) / 1e6
                            for row in rows))

plt.rcParams.update({'font.family': 'serif', 'font.size': 9,
                     'axes.linewidth': 0.75, 'axes.labelsize': 9})
month = np.arange(1, 13)
colors = np.array([[162, 208, 124], [108, 174, 72], [67, 133, 44], [15, 58, 11]]) / 255
ramp = np.stack([np.interp(np.linspace(0, 1, len(tracking_weights)),
                           np.linspace(0, 1, len(colors)), colors[:, channel])
                 for channel in range(3)], axis=1)
dam_names = ['McNary', 'John Day', 'The Dalles', 'Bonneville']
month_labels = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']


def draw_tracking(ax, lo, rf, curves, title, ylabel):
    ymin = 5 * np.floor(min(lo.min(), rf.min(), np.min(curves)) / 5) - 5
    ymax = 5 * np.ceil(max(lo.max(), rf.max(), np.max(curves)) / 5) + 5
    ax.fill_between(month, lo, ymin, color='#e6e3df', linewidth=0)
    ax.plot(month, lo, '--', color='black', lw=1.0, label='P20 floor')
    ax.plot(month, rf, color='#2a78d6', lw=1.7, label='Reference')
    for theta, values, color in zip(tracking_weights, curves, ramp):
        ax.plot(month, values, color=color, marker='o', markersize=3.7, lw=1.35,
                label=rf'$\theta={theta}$')
    ax.set(xlim=(1, 12), ylim=(ymin, ymax), xticks=month,
           xticklabels=month_labels, ylabel=ylabel)
    ax.set_title(title, fontsize=10)
    ax.tick_params(direction='in', top=True, right=True)


for show_mean in (True, False):
    if show_mean:
        fig = plt.figure(figsize=(7.5, 4.6), layout='constrained')
        grid = fig.add_gridspec(3, 1, height_ratios=[2.25, 1.45, 0.36])
        ax_storage = fig.add_subplot(grid[0])
        draw_tracking(ax_storage, floor.mean(axis=1), reference.mean(axis=1),
                      [v.mean(axis=1) for v in storage], 'Mean across four reservoirs',
                      'Mean storage per dam\n($10^6$ m$^3$)')
        tracking_axes = [ax_storage]
        ax_calibration = fig.add_subplot(grid[1])
        ax_legend = fig.add_subplot(grid[2])
        output = 'fig_tracking_calibration_mean_e050'
    else:
        fig = plt.figure(figsize=(7.5, 6.5), layout='constrained')
        grid = fig.add_gridspec(4, 2, height_ratios=[1.8, 1.8, 1.45, 0.30])
        tracking_axes = []
        for i, name in enumerate(dam_names):
            ax = fig.add_subplot(grid[i // 2, i % 2])
            draw_tracking(ax, floor[:, i], reference[:, i], [v[:, i] for v in storage],
                          name, 'Storage ($10^6$ m$^3$)' if i % 2 == 0 else '')
            tracking_axes.append(ax)
        ax_calibration = fig.add_subplot(grid[2, :])
        ax_legend = fig.add_subplot(grid[3, :])
        output = 'fig_tracking_calibration_all_dams_e050'

    fig.suptitle(r'DDU, $\epsilon=0.05$, three paired scenarios', fontsize=11)
    handles, labels = tracking_axes[0].get_legend_handles_labels()
    ax_legend.axis('off')
    ax_legend.legend(handles, labels, loc='center', ncols=4, frameon=False,
                     handlelength=2.2, columnspacing=1.65, fontsize=8.5)

    ax_calibration.plot(calibration_weights, calibration, color='#0072b2',
                        marker='o', markersize=4.6, linewidth=1.7)
    ax_calibration.set_xscale('log', base=2)
    ax_calibration.set(xticks=tracking_weights, xticklabels=[str(t) for t in tracking_weights],
                       xlim=(min(tracking_weights), max(tracking_weights)),
                       xlabel=r'Tracking weight $\theta$', ylabel='Revenue − penalty\n($M)')
    ax_calibration.ticklabel_format(axis='y', style='plain', useOffset=False)
    ax_calibration.grid(False)
    ax_calibration.spines['top'].set_visible(False)
    ax_calibration.spines['right'].set_visible(False)
    ax_calibration.margins(y=0.12)
    fig.align_ylabels(tracking_axes[::2] + [ax_calibration])

    for ext in ('pdf', 'png'):
        fig.savefig(OUT / f'{output}.{ext}', dpi=300)
