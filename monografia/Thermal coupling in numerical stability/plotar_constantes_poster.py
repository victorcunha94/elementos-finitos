"""Pós-processamento dos resultados salvos pelo ASCoT; não resolve autoproblemas."""
from pathlib import Path
import json
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter

PASTA = Path(__file__).resolve().parent
DADOS = PASTA.parent / 'ASCoT_Firedrake/resultados_analise/darcy_ascot_4srxgxm6/resultados.json'
PARES = ['RT1-DG0', 'RT2-DG1', 'BDM1-DG0', 'CG2-CG1', 'CG1-DG0', 'RT2-DG0', 'CG2-DG1']

def plotar(arquivo=DADOS):
    dados = json.loads(Path(arquivo).read_text())
    assert dados['concluido'], 'Resultados incompletos.'
    pares = {'-'.join(f'{f}{g}' for f, g in re.findall(r'(CG|DG|RT|BDM)(\d+)', p['elemento'])): p for p in dados['pares']}
    plt.rcParams.update({'font.size': 16, 'axes.labelsize': 18, 'xtick.labelsize': 14, 'ytick.labelsize': 15, 'pdf.fonttype': 42})
    destino = PASTA / 'Figures'
    destino.mkdir(exist_ok=True)
    for campo, simbolo in [('beta_h', r'$\beta_h$'), ('alpha_h', r'$\alpha_h$')]:
        fig, ax = plt.subplots(figsize=(8, 6), layout='constrained')
        for i, nome in enumerate(PARES):
            par = pares[nome]
            cs = par['condicoes'][campo]['constantes']
            h, y = [c['h'] for c in cs], [c['valor'] for c in cs]
            assert min(h + y) > 0, 'Log-log exige valores positivos.'
            ax.loglog(h, y, label=nome, color=plt.get_cmap('tab10')(i),
                      marker=['o', 's', '^', 'D', 'v', 'P', 'X'][i],
                      markersize=10-i*.55, markerfacecolor='none', markeredgewidth=1.4,
                      linewidth=1.8, linestyle='-' if par['estavel'] else '--')
        ax.set_xlim(max(h)*1.08, min(h)/1.08)
        ax.xaxis.set_major_locator(FixedLocator(h))
        ax.xaxis.set_major_formatter(FixedFormatter([f'{x:.3f}' for x in h]))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set(xlabel=r'$h$ (refinamento $\rightarrow$)', ylabel=simbolo)
        ax.grid(True, which='both', alpha=.2)
        if campo == 'beta_h':
            ax.axhline((2*3.141592653589793**2/(1+2*3.141592653589793**2))**.5,
                       color='black', linestyle='-.', linewidth=1.7,
                       label=r'$\beta$ contínuo')
            ax.set_ylim(.55, 1.04)
            ticks = [.6, .7, .8, .9, 1.0]
            ax.yaxis.set_major_locator(FixedLocator(ticks))
            ax.yaxis.set_major_formatter(FixedFormatter([str(x) for x in ticks]))
            ax.yaxis.set_minor_formatter(NullFormatter())
            loc = 'lower left'
        else:
            # Triângulo log-log: razão entre incrementos logarítmicos igual a 2.
            h0, h1, y0 = .32, .20, .25
            y1 = y0*(h1/h0)**2
            ax.plot([h0, h1, h1, h0], [y0, y0, y1, y0],
                    color='.35', linewidth=1.7)
            ax.annotate('1', ((h0*h1)**.5, y0), xytext=(0, 5),
                        textcoords='offset points', ha='center', fontsize=15)
            ax.annotate('2', (h1, (y0*y1)**.5), xytext=(7, 0),
                        textcoords='offset points', va='center', fontsize=15)
            ax.text(.31, .065, r'Inclinação $2$ ($h^2$)', color='.3', fontsize=14)
            ax.set_ylim(7e-5, 1.6)
            loc = 'center left'
        ax.legend(loc=loc, ncol=2, fontsize=14, framealpha=.96, edgecolor='.75', columnspacing=.8)
        for ext in ['pdf', 'png']:
            fig.savefig(destino / f'constantes_{campo}.{ext}', dpi=240)
        plt.close(fig)

if __name__ == '__main__':
    plotar()
