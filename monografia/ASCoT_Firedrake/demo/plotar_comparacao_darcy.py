"""Pós-processamento sem Firedrake/ASCoT: lê resultados.json, não resolve nada.
Uso: python demo/plotar_comparacao_darcy.py resultados_analise/darcy_ascot_...
"""
from pathlib import Path
import json
import csv
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def nome(par):
    partes = re.findall(r'(CG|DG|RT|BDM)(\d+)', par['elemento'])
    return '-'.join(f'{f}{g}' for f, g in partes)


def plotar(pasta, matrizes=True):
    pasta = Path(pasta)
    dados = json.loads((pasta / 'resultados.json').read_text())
    if not dados.get('concluido'):
        raise ValueError('Execução incompleta: não publicar resultados parciais.')
    linhas = []
    for par in dados['pares']:
        for condicao, valores in par['condicoes'].items():
            for i, c in enumerate(valores['constantes']):
                linhas.append(dict(par=nome(par), condicao=condicao, **c,
                                   taxa=valores['taxas'][i-1] if i else '',
                                   condicao_estavel=valores['estavel'],
                                   brezzi_estavel=par['estavel']))
    with (pasta / 'resumo.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=linhas[0].keys())
        writer.writeheader()
        writer.writerows(linhas)
    selecao = ['RT1-DG0', 'RT2-DG1', 'BDM1-DG0', 'CG2-CG1',
               'CG1-DG0', 'RT2-DG0', 'CG2-DG1']
    grupos = [('selecao', [p for p in dados['pares'] if nome(p) in selecao])]
    grupos += [(familia, [p for p in dados['pares'] if nome(p).startswith(familia)])
               for familia in ['CG', 'RT', 'BDM']]
    for grupo, pares in grupos:
        for campo, simbolo in [('beta_h', r'$\beta_h$'), ('alpha_h', r'$\alpha_h$')]:
            fig, ax = plt.subplots(figsize=(7, 10), constrained_layout=True)
            for i, par in enumerate(pares):
                cs = par['condicoes'][campo]['constantes']
                if not cs:
                    continue  # ASCoT não calcula alpha se beta for singular.
                if any(c['h'] <= 0 or c['valor'] <= 0 for c in cs):
                    raise ValueError(f'Escala log-log exige valores positivos: {nome(par)}, {campo}. '
                                     'Zeros não podem ser substituídos por valores artificiais.')
                ax.plot([c['h'] for c in cs], [c['valor'] for c in cs],
                        marker=['o', 's', '^', 'D', 'v', 'P', 'X', '*'][i % 8],
                        linestyle='-' if par['estavel'] else '--',
                        label=nome(par), markersize=6)
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.invert_xaxis()
            ax.set(xlabel='h (refinamento →)', ylabel=simbolo,
                   title=f'Darcy / ASCoT: {simbolo}\n'+('Sete pares selecionados' if grupo=='selecao' else f'Família {grupo}'))
            ax.grid(True, which='both', alpha=.25)
            ax.legend(loc='upper center', bbox_to_anchor=(.5, -.12), ncol=2, fontsize=9)
            fig.suptitle('Quadrado unitário; normas H(div) × L²\n'
                         'Traço cheio: aprovado em ambas as condições', fontsize=10)
            for ext in ['pdf', 'png']:
                fig.savefig(pasta / f'{grupo}_{campo}.{ext}', dpi=220)
            plt.close(fig)
    # Tabela diretamente dos valores e das classificações retornados pelo ASCoT.
    tabela = [r'\begin{tabular}{lrrrrl}', r'\toprule',
              r'Par & $\beta_2$ & $\beta_8$ & $\alpha_2$ & $\alpha_8$ & Brezzi\\', r'\midrule']
    for par in grupos[0][1]:
        vals=[]
        for campo in ['beta_h','alpha_h']:
            cs=par['condicoes'][campo]['constantes']
            vals += [f'{cs[i]["valor"]:.4g}' if cs else '--' for i in [0,-1]]
        tabela.append(nome(par).replace('-', '--')+' & '+' & '.join(vals)+' & '+('Aprovado' if par['estavel'] else 'Reprovado')+r'\\')
    tabela += [r'\bottomrule', r'\end{tabular}']
    (pasta/'tabela_selecao.tex').write_text('\n'.join(tabela))
    imagens = {'RT1':'rt0', 'RT2':'rt1', 'BDM1':'bdm1',
               'CG1':'p1', 'CG2':'p2', 'DG0':'dg0', 'DG1':'dg1'}
    quadro = [r"\begin{tabular}{lccrrl}", r"\toprule",
              r"Par & Velocidade & Pressão & $\beta_8$ & $\alpha_8$ & Brezzi\\", r"\midrule"]
    for par in grupos[0][1]:
        velocidade, pressao = nome(par).split('-')
        figuras = [r"\raisebox{-.5\height}{\includegraphics[width=1.3cm,height=1.1cm,keepaspectratio]{Images/quadro_"+imagens[c]+r".pdf}}"
                   for c in [velocidade, pressao]]
        valores = []
        for campo in ['beta_h', 'alpha_h']:
            cs = par['condicoes'][campo]['constantes']
            valores.append(f"{cs[-1]['valor']:.4g}" if cs else '--')
        quadro.append(nome(par).replace('-', '--')+' & '+' & '.join(figuras+valores)+
                      ' & '+('Aprovado' if par['estavel'] else 'Reprovado')+r"\\[8pt]")
    quadro += [r"\bottomrule", r"\end{tabular}"]
    (pasta/'quadro_selecao.tex').write_text('\n'.join(quadro))
    from plotar_matrizes_pares import plotar as plotar_matrizes
    if matrizes:
        plotar_matrizes(pasta)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pasta', type=Path)
    plotar(parser.parse_args().pasta)
