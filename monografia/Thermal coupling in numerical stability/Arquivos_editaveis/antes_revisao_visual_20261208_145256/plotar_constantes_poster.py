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
    plt.rcParams.update({'font.size': 13, 'axes.labelsize': 15, 'pdf.fonttype': 42})
    destino = PASTA / 'Figures'
    destino.mkdir(exist_ok=True)
    for campo, simbolo in [('beta_h', r'$\beta_h$'), ('alpha_h', r'$\alpha_h$')]:
        fig, ax = plt.subplots(figsize=(6.5, 7), layout='constrained')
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
            ax.set_ylim(.55, 1.04)
            ticks = [.6, .7, .8, .9, 1.0]
            ax.yaxis.set_major_locator(FixedLocator(ticks))
            ax.yaxis.set_major_formatter(FixedFormatter([str(x) for x in ticks]))
            ax.yaxis.set_minor_formatter(NullFormatter())
            loc = 'lower left'
        else:
            ax.set_ylim(7e-5, 1.6)
            loc = 'center left'
        ax.legend(loc=loc, ncol=2, fontsize=13, framealpha=.96, edgecolor='.75', columnspacing=.8)
        for ext in ['pdf', 'png']:
            fig.savefig(destino / f'constantes_{campo}.{ext}', dpi=240)
        plt.close(fig)

if __name__ == '__main__':
    plotar()
