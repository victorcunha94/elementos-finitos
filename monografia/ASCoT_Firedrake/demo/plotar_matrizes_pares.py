"""Exportar cada matriz separadamente, a partir dos NPZ do demo comparativo.
Uso: python demo/plotar_matrizes_pares.py resultados_analise/pares_darcy_...
"""
from pathlib import Path
import numpy as np
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plotar(pasta):
    pasta = Path(pasta)
    destino = pasta / 'matrizes_individuais'
    destino.mkdir(exist_ok=True)
    titulos = {'J': 'Operador de Darcy', 'Mv': 'Norma da velocidade H(div)',
               'D': 'Acoplamento pela divergência', 'Mq': 'Norma da pressão L²'}
    for arquivo in sorted(pasta.glob('matrizes_*_N4.npz')):
        with np.load(arquivo) as dados:
            nome = str(dados['nome'])
            partes = re.findall(r'(CG|DG|RT|BDM)(\d+)', nome)
            if len(partes) == 2:
                nome = '-'.join(f'{familia}{grau}' for familia, grau in partes)
            nv = int(dados['nv'])
            par = arquivo.stem.removeprefix('matrizes_').removesuffix('_N4')
            for chave, titulo in titulos.items():
                A = dados[chave]
                mask = abs(A) > 1e-12
                fig, ax = plt.subplots(figsize=(6, 6.8), constrained_layout=True)
                ax.spy(mask, markersize=2, color='#205b8d')
                if chave == 'J':
                    ax.axhline(nv-.5, color='#c44536', lw=1)
                    ax.axvline(nv-.5, color='#c44536', lw=1)
                ax.set(xlabel='Índice da coluna', ylabel='Índice da linha',
                       title=f'{nome} • N=4\n{chave}: {titulo}\n'
                             f'{A.shape[0]} × {A.shape[1]} • {mask.sum()} entradas exibidas')
                ax.xaxis.set_ticks_position('bottom')
                fig.text(.5, .01, 'Graus livres; pontos: |entrada| > 10⁻¹²', ha='center', fontsize=10)
                for ext in ('png', 'pdf'):
                    fig.savefig(destino / f'{par}_{chave}.{ext}', dpi=220)
                plt.close(fig)
    return destino


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pasta', type=Path)
    print(plotar(parser.parse_args().pasta))
