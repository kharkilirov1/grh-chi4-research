"""Plot the complete finite witness norms; no asymptotic fit is performed."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader((HERE / 'witness_norms_10000.csv').open()))
rows = [r for r in rows if int(r['D']) >= 24]
x = np.array([int(r['D']) for r in rows])
q = np.array([float(r['Q']) for r in rows])
core = np.array([float(r['Q_core']) for r in rows])
tail = q - core
C4 = 0.155567979923585928862158053839
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11,
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.labelcolor':'#253349', 'text.color':'#253349',
                     'xtick.color':'#526176', 'ytick.color':'#526176'})
fig, axes = plt.subplots(1, 2, figsize=(13.7, 6.3), gridspec_kw={'wspace':0.27})
fig.patch.set_facecolor('#fafbfd')
for ax in axes:
    ax.set_facecolor('#fafbfd')
    ax.set_xscale('log')
    ax.set_xlim(24, 10500)
    ax.set_xticks([30, 100, 300, 1000, 3000, 10000])
    ax.get_xaxis().set_major_formatter(ScalarFormatter())
    ax.set_xlabel('Порог D')
    ax.grid(True, which='major', color='#dce3eb', linewidth=.7)

axes[0].plot(x, q*np.log(x), color='#255bba', lw=2.3, label=r'Вся ошибка $Q(D)\log D$')
axes[0].plot(x, core*np.log(x), color='#129385', lw=1.8,
             label=r'Часть при $x\geq 1/D$, умноженная на $\log D$')
axes[0].axhline(C4, color='#b36a2b', lw=1.5, ls='--', label=r'$C_4=0.155568$: условный ориентир')
axes[0].set_ylim(.115, .195)
axes[0].set_ylabel('Нормированная квадратичная ошибка')
axes[0].set_title('Масштаб ошибки близок к 1 / log D', loc='left', pad=15, weight='bold')
axes[0].legend(loc='upper right', frameon=False, fontsize=9)
axes[0].annotate('0.16635', xy=(10000, q[-1]*np.log(x[-1])),
                 xytext=(5200,.179), color='#255bba', fontsize=10,
                 arrowprops={'arrowstyle':'-', 'color':'#255bba'})

axes[1].set_yscale('log')
axes[1].plot(x, q, color='#255bba', lw=2.3, label='Вся ошибка Q(D)')
axes[1].plot(x, core, color='#129385', lw=1.8, label=r'Часть при $x\geq 1/D$')
axes[1].plot(x, tail, color='#ab5d8e', lw=1.4, alpha=.9, label=r'Хвост при $0<x<1/D$')
axes[1].set_ylim(.00065,.09)
axes[1].set_ylabel('Квадрат нормы ошибки')
axes[1].set_title('Где находится ошибка', loc='left', pad=15, weight='bold')
axes[1].legend(loc='upper right', frameon=False, fontsize=10)
axes[1].text(.04,.07, 'D = 10 000\nQ = 0.0180615\n91.4% — часть при x ≥ 1/D',
             transform=axes[1].transAxes, ha='left', va='bottom',
             fontsize=11, bbox={'boxstyle':'round,pad=.6','fc':'#eaf0f7','ec':'none'})

fig.suptitle('Сглаженный свидетель Мёбиуса для χ₄', x=.065, y=.97, ha='left',
             fontsize=19, weight='bold')
fig.text(.065, .91, 'Полная конечная матрица Грама • все целые D от 24 до 10 000 • без обрезания интеграла по высоте',
         fontsize=10, color='#526176')
fig.text(.065, .045, 'Численная диагностика не доказывает предел. Ориентир для полного Q условен: GRH, простые нули и ожидаемый аналог BCF.\n'
         'Разбиение справа выполнено по переменной x; это не разбиение интеграла Меллина по высоте t.',
         fontsize=9, color='#526176', linespacing=1.6)
fig.subplots_adjust(left=.065, right=.98, bottom=.2, top=.8)
fig.savefig(HERE/'witness_results.png', dpi=180)
fig.savefig(HERE/'witness_results.pdf')
print(HERE/'witness_results.png')
