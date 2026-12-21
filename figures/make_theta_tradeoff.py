"""Generation and realized IVI for the original Fig. 6 DDU trajectory."""

import csv
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'figures_out'
OUT.mkdir(exist_ok=True)

THETAS = [100, 200, 400, 800, 1600, 3200]
SCENARIO = 1
EPSILON = 0.01
METHOD = 'BON'
GEN_COLOR = '#0072b2'
IVI_COLOR = '#b85c00'

generation = []
ivi = []
revenue_after_penalty = []
for theta in THETAS:
    tag = f'BPA_HL2_TH{theta:07d}'
    with (ROOT / 'results' / 'runs' / tag / f'summary_{tag}.csv').open() as f:
        rows = [row for row in csv.DictReader(f)
                if row['policy'] == 'DDU' and row['method'] == METHOD
                and int(row['scen']) == SCENARIO
                and abs(float(row['eps']) - EPSILON) < 1e-10]
    assert len(rows) == 1 and int(rows[0]['hours']) == 8760, f'Incomplete run: {tag}'
    generation.append(float(rows[0]['energy_MWh']) / 1000)
    ivi.append(float(rows[0]['lower_ivi_kaf']) * 1.23348)
    # Table IV values curtailment at the scheduled mean tariff.
    penalty = float(rows[0]['curtail_MWh']) * float(rows[0]['price_mean'])
    revenue_after_penalty.append((float(rows[0]['revenue_sched_usd']) - penalty) / 1e6)

plt.rcParams.update({'font.family': 'serif', 'font.size': 11})
fig, ax_gen = plt.subplots(figsize=(7.0, 3.8), layout='constrained')
ax_ivi = ax_gen.twinx()

gen_line, = ax_gen.plot(THETAS, generation, color=GEN_COLOR, marker='o',
                       linewidth=2, label='Generation')
ivi_line, = ax_ivi.plot(THETAS, ivi, color=IVI_COLOR, marker='s',
                       linewidth=2, label='IVI')

ax_gen.set_xscale('log', base=2)
ax_gen.set_xticks(THETAS, labels=[f'{theta:,}' for theta in THETAS])
ax_gen.set_xlabel(r'Tracking weight $\theta$')
ax_gen.set_ylabel('Generation (GWh)', color=GEN_COLOR)
ax_ivi.set_ylabel(r'IVI ($10^6$ m$^3$)', color=IVI_COLOR)
ax_gen.tick_params(axis='y', colors=GEN_COLOR)
ax_ivi.tick_params(axis='y', colors=IVI_COLOR)
ax_gen.spines['left'].set_color(GEN_COLOR)
ax_gen.spines['right'].set_visible(False)
ax_ivi.spines['right'].set_color(IVI_COLOR)
ax_ivi.spines['left'].set_visible(False)
ax_gen.spines['top'].set_visible(False)
ax_ivi.spines['top'].set_visible(False)
ax_gen.grid(axis='x', color='#e3e3e3', linewidth=0.7)
ax_gen.set_title(r'DDU, scenario 1, BON, $\epsilon=0.01$')
ax_gen.legend(handles=[gen_line, ivi_line], loc='upper right', frameon=False)

for ext in ('pdf', 'png'):
    fig.savefig(OUT / f'fig_theta_tradeoff_base.{ext}', dpi=300)

# A direct performance trade-off uses both metrics in their original units.
# A weight is dominated if another tested weight has at least as much
# generation and at most as much IVI, and improves one of those strictly.
dominated = [any(other_energy >= energy and other_ivi <= violation
                 and (other_energy > energy or other_ivi < violation)
                 for other_energy, other_ivi in zip(generation, ivi))
             for energy, violation in zip(generation, ivi)]

fig_tradeoff, ax = plt.subplots(figsize=(6.5, 4.1), layout='constrained')
ax.plot(generation, ivi, color='#a3a3a3', linewidth=1.1, zorder=1)
for theta, energy, violation, is_dominated in zip(THETAS, generation, ivi, dominated):
    ax.scatter(energy, violation, s=58, color='#a3a3a3' if is_dominated else GEN_COLOR,
               edgecolor='white', linewidth=0.9, zorder=3)
    if theta == 400:
        ax.scatter(energy, violation, s=120, facecolor='none', edgecolor=GEN_COLOR,
                   linewidth=1.1, zorder=4)
    offsets = {100: (-7, 8), 200: (-7, -14), 400: (-8, 10)}
    offset = offsets.get(theta, (7, 8))
    ax.annotate(rf'$\theta={theta:,}$', (energy, violation),
                xytext=offset, textcoords='offset points',
                ha='right' if offset[0] < 0 else 'left', fontsize=10)

ax.set_xlabel('Generation (GWh)')
ax.set_ylabel(r'IVI ($10^6$ m$^3$)')
ax.set_title(r'DDU, scenario 1, BON, $\epsilon=0.01$')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.margins(x=0.12, y=0.13)
ax.text(0.98, 0.03, 'Higher generation, lower IVI', transform=ax.transAxes,
        ha='right', va='bottom', fontsize=9, color='#555555')

for ext in ('pdf', 'png'):
    fig_tradeoff.savefig(OUT / f'fig_theta_tradeoff_pareto_base.{ext}', dpi=300)

# Compare realized revenue less the Table IV curtailment penalty.
fig_revenue, ax = plt.subplots(figsize=(6.5, 3.6), layout='constrained')
ax.plot(THETAS, revenue_after_penalty, color=GEN_COLOR, marker='o', linewidth=2)
ax.set_xscale('log', base=2)
ax.set_xticks(THETAS, labels=[f'{theta:,}' for theta in THETAS])
ax.set_xlabel(r'Tracking weight $\theta$')
ax.set_ylabel('Revenue − curtailment penalty ($M)')
ax.set_title(r'DDU, scenario 1, BON, $\epsilon=0.01$')
ax.ticklabel_format(axis='y', style='plain', useOffset=False)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.margins(y=0.13)

for ext in ('pdf', 'png'):
    fig_revenue.savefig(OUT / f'fig_theta_revenue_penalty_base.{ext}', dpi=300)

# Read the already completed epsilon=0.05 grids with a common scenario set.
def grid_rows(prefix, weights, method, scenarios):
    groups = []
    for theta in weights:
        tag = f'{prefix}{theta:07d}'
        with (ROOT / 'results' / 'runs' / tag / f'summary_{tag}.csv').open() as f:
            rows = [row for row in csv.DictReader(f)
                    if row['policy'] == 'DDU' and row['method'] == method
                    and int(row['scen']) in scenarios
                    and abs(float(row['eps']) - 0.05) < 1e-10]
        assert sorted(int(row['scen']) for row in rows) == scenarios, tag
        assert all(int(row['hours']) == 8760 for row in rows), tag
        groups.append(rows)
    return groups


def net_revenue_means(prefix, weights, method, scenarios):
    return [mean((float(row['revenue_sched_usd'])
                  - float(row['curtail_MWh']) * float(row['price_mean'])) / 1e6
                 for row in rows)
            for rows in grid_rows(prefix, weights, method, scenarios)]


headline_weights = [100, 200, 400, 800]
calibration_weights = [200, 400, 600, 800, 1000, 1200, 1400]
fig_multi, ax = plt.subplots(figsize=(6.5, 3.9), layout='constrained')
for prefix, weights, method, scenarios, color, marker in [
        ('BPA_HL2_TH', headline_weights, 'SSH', list(range(1, 5)), GEN_COLOR, 'o'),
        ('BPA_HL2_TH', headline_weights, 'BON', list(range(1, 5)), IVI_COLOR, 's'),
        ('BPA_TH7_P20_TH', calibration_weights, 'BON', list(range(1, 11)), '#39834a', '^')]:
    values = net_revenue_means(prefix, weights, method, scenarios)
    ax.plot(weights, values, color=color, marker=marker, linewidth=1.7,
            label=f'{method}, {len(scenarios)} scenarios')
ax.set_xticks(sorted(set(headline_weights + calibration_weights)))
ax.set_xlabel(r'Tracking weight $\theta$')
ax.set_ylabel('Revenue − curtailment penalty ($M)')
ax.set_title(r'DDU, $\epsilon=0.05$, paired scenarios')
ax.ticklabel_format(axis='y', style='plain', useOffset=False)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.legend(frameon=False, loc='upper right')
ax.margins(y=0.15)

for ext in ('pdf', 'png'):
    fig_multi.savefig(OUT / f'fig_theta_revenue_penalty_multiscenario.{ext}', dpi=300)

ssh_values = net_revenue_means('BPA_HL2_TH', headline_weights, 'SSH', list(range(1, 5)))
fig_ssh, ax = plt.subplots(figsize=(6.0, 3.6), layout='constrained')
ax.plot(headline_weights, ssh_values, color=GEN_COLOR, marker='o', linewidth=2)
ax.set_xscale('log', base=2)
ax.set_xticks(headline_weights, labels=[str(theta) for theta in headline_weights])
ax.set_xlabel(r'Tracking weight $\theta$')
ax.set_ylabel('Revenue − curtailment penalty ($M)')
ax.set_title(r'DDU, SSH, $\epsilon=0.05$, four scenarios')
ax.ticklabel_format(axis='y', style='plain', useOffset=False)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.margins(y=0.15)

for ext in ('pdf', 'png'):
    fig_ssh.savefig(OUT / f'fig_theta_revenue_penalty_ssh_e050.{ext}', dpi=300)

# The theta=100 run has four scenarios, so use those same four across the
# original headline and broader calibration grids for this comparison.
bon_weights = [100] + calibration_weights
bon_values = (net_revenue_means('BPA_HL2_TH', [100], 'BON', list(range(1, 5)))
              + net_revenue_means('BPA_TH7_P20_TH', calibration_weights, 'BON', list(range(1, 5))))
fig_bon, ax = plt.subplots(figsize=(6.5, 3.6), layout='constrained')
ax.plot(bon_weights, bon_values, color=GEN_COLOR, marker='o', linewidth=2)
ax.set_xticks(bon_weights)
ax.set_xlabel(r'Tracking weight $\theta$')
ax.set_ylabel('Revenue − curtailment penalty ($M)')
ax.set_title(r'DDU, $\epsilon=0.05$, four scenarios')
ax.ticklabel_format(axis='y', style='plain', useOffset=False)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.margins(y=0.15)

for ext in ('pdf', 'png'):
    fig_bon.savefig(OUT / f'fig_theta_revenue_penalty_bon_e050.{ext}', dpi=300)

bon_rows = (grid_rows('BPA_HL2_TH', [100], 'BON', list(range(1, 5)))
            + grid_rows('BPA_TH7_P20_TH', calibration_weights, 'BON', list(range(1, 5))))
bon_generation = [mean(float(row['energy_MWh']) / 1000 for row in rows) for rows in bon_rows]
bon_ivi = [mean(float(row['lower_ivi_kaf']) * 1.23348 for row in rows) for rows in bon_rows]
bon_dominated = [any(other_energy >= energy and other_ivi <= violation
                     and (other_energy > energy or other_ivi < violation)
                     for other_energy, other_ivi in zip(bon_generation, bon_ivi))
                 for energy, violation in zip(bon_generation, bon_ivi)]

fig_pareto, ax = plt.subplots(figsize=(6.5, 4.1), layout='constrained')
ax.plot(bon_generation, bon_ivi, color='#a3a3a3', linewidth=1.1, zorder=1)
offsets = {100: (-6, 9), 200: (7, 9), 400: (7, -15), 600: (7, 9),
           800: (-9, 9), 1000: (-8, -15), 1200: (-8, 9), 1400: (7, -15)}
for theta, energy, violation, is_dominated in zip(bon_weights, bon_generation, bon_ivi, bon_dominated):
    ax.scatter(energy, violation, s=58, color='#a3a3a3' if is_dominated else GEN_COLOR,
               edgecolor='white', linewidth=0.9, zorder=3)
    if theta == 400:
        ax.scatter(energy, violation, s=120, facecolor='none', edgecolor=GEN_COLOR,
                   linewidth=1.1, zorder=4)
    offset = offsets[theta]
    ax.annotate(rf'$\theta={theta:,}$', (energy, violation),
                xytext=offset, textcoords='offset points',
                ha='right' if offset[0] < 0 else 'left', fontsize=10)

ax.set_xlabel('Generation (GWh)')
ax.set_ylabel(r'IVI ($10^6$ m$^3$)')
ax.set_title(r'DDU, $\epsilon=0.05$, four scenarios')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(color='#e3e3e3', linewidth=0.7)
ax.margins(x=0.19, y=0.15)

for ext in ('pdf', 'png'):
    fig_pareto.savefig(OUT / f'fig_theta_tradeoff_pareto_bon_e050.{ext}', dpi=300)

for theta, energy, violation in zip(THETAS, generation, ivi):
    print(f'{theta:>5}: {energy:,.2f} GWh, {violation:,.2f} Mm^3')
