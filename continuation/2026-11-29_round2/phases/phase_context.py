#!/usr/bin/env python3
"""Sampled phase periods and descriptive plots; no fitted asymptotic model."""
from pathlib import Path
import hashlib, json
import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

def compute():
    roots = []
    for precision in (80, 120):
        with mp.workdps(precision):
            z = mp.findroot(lambda s: mp.dirichlet(s, [0, 1, 0, -1]),
                            (mp.mpc('.5', '6'), mp.mpc('.5', '6.1')))
            roots.append({'precision': precision, 'real': mp.nstr(z.real, 70),
                          'imaginary': mp.nstr(z.imag, 70),
                          'residual': mp.nstr(abs(mp.dirichlet(z, [0, 1, 0, -1])), 10)})
    mp.mp.dps = 80
    t = mp.mpf(roots[-1]['imaginary'])
    rows = []
    for ratio in (2, 3):
        for multiplier in (1, 2):
            phase = multiplier*t*mp.log(ratio)
            frequency = phase/(2*mp.pi)
            integer = mp.nint(frequency)
            alias = frequency-integer
            period = 1/abs(alias)
            rows.append({'ratio': ratio, 'phase_multiplier': multiplier,
                         'phase_per_step': mp.nstr(phase, 60),
                         'cycles_per_step': mp.nstr(frequency, 60),
                         'nearest_integer_frequency': int(integer),
                         'signed_alias_frequency': mp.nstr(alias, 60),
                         'sampled_period_steps': mp.nstr(period, 60)})
    result = {'assertion_status': 'вычислено', 'grh_proved': False,
              'numeric_status': 'diagnostic; no interval certificate',
              'hypothesis_status': 'предположение: either phase law for the actual gamma sequence',
              'formula': 'T=1/abs(m*t1*log(r)/(2*pi)-nearest_integer)',
              'root_near_6_02': roots, 'rows': rows,
              'ratio3_sample_count': 8, 'ratio3_gamma_indices': [0, 7],
              'first_to_last_gamma_index_span': 7,
              'model_fitting_performed': False,
              'scope': 'Frequency aliasing identities and numeric periods; the supplied t1 label is not a proof of a zero ordering or a gamma asymptotic.'}
    (HERE/'PHASE_PERIODS.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    return result

def plots():
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    data = json.loads((ROOT/'numerics/ratio3_summary.json').read_text())
    dy = json.loads((ROOT/'inputs/high_k13_results.json').read_text())
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'figure.facecolor': 'white', 'savefig.facecolor': 'white'})
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.3), constrained_layout=True)
    rows = [(dy['steps'], 'Сетка отношения 2', '#315b87', axes[0]),
            (data['steps'], 'Сетка отношения 3', '#a34d32', axes[1])]
    for steps, title, color, ax in rows:
        ks = [int(row['k']) for row in steps]
        gs = [float(row['gamma_k']) for row in steps]
        ax.plot(ks, gs, 'o-', color=color, linewidth=1.8, markersize=5)
        ax.set(xlabel='Индекс перехода k', ylabel=r'$\gamma_k$', title=title)
        ax.set_xticks(ks)
        ax.set_ylim(bottom=0)
        ax.grid(axis='y', alpha=.18)
    ymax = 1.08*max(float(row['gamma_k']) for steps, _, _, _ in rows for row in steps)
    for ax in axes:
        ax.set_ylim(0, ymax)
    fig.suptitle('Вычислено: конечные относительные выигрыши', fontsize=14)
    fig.savefig(HERE/'gamma_grids.png', dpi=190)
    fig.savefig(HERE/'gamma_grids.svg')
    plt.close(fig)

    records = [json.loads((ROOT/'numerics/coefficients'/f'increment_k{k:02d}.json').read_text())
               for k in range(3, 11)]
    matrix = np.array([[float(b['absolute_L1_fraction']) for b in row['coordinate_bins']]
                       for row in records]) * 100
    fig, ax = plt.subplots(figsize=(11.8, 4.9), constrained_layout=True)
    im = ax.imshow(matrix, cmap='Blues', aspect='auto', vmin=0, vmax=max(50, matrix.max()))
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            ax.text(j, i, f'{matrix[i,j]:.1f}', ha='center', va='center',
                    color='white' if matrix[i,j] > .55*max(50, matrix.max()) else '#172f49')
    ax.set_xticks(range(10), [f'({j/10:.1f}, {(j+1)/10:.1f}]' for j in range(10)], rotation=25)
    ax.set_yticks(range(8), [f'k={row["k"]}, N={row["N_fine"]}' for row in records])
    ax.set(xlabel='Координата i/N более мелкой сетки',
           title='Вычислено: распределение суммы |cᵢ| по координате, %')
    fig.colorbar(im, ax=ax, label='Доля суммы абсолютных коэффициентов, %')
    fig.savefig(HERE/'coefficient_mass.png', dpi=190)
    fig.savefig(HERE/'coefficient_mass.svg')
    plt.close(fig)
    receipts = {'assertion_status': 'вычислено', 'grh_proved': False,
                'plots': [{'name': p.name, 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                          for p in sorted(HERE.glob('*.png'))],
                'scope': 'Descriptive data plots; L1 coefficient mass is not a Hilbert-space energy density.'}
    (HERE/'PLOT_RECEIPT.json').write_text(json.dumps(receipts, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    return receipts

if __name__ == '__main__':
    print(json.dumps(compute(), ensure_ascii=False, indent=2))
    if (ROOT/'numerics/ratio3_summary.json').is_file():
        print(json.dumps(plots(), ensure_ascii=False, indent=2))
