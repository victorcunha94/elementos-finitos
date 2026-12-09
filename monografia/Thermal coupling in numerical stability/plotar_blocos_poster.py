"""Lê os operadores de Darcy salvos; não monta nem resolve sistemas."""
from pathlib import Path
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PASTA = Path(__file__).resolve().parent
DADOS = PASTA.parent / 'ASCoT_Firedrake/resultados_analise/darcy_ascot_4srxgxm6'

def plotar(pasta=DADOS):
    for arquivo in Path(pasta).glob('matrizes_*_N4.npz'):
        with np.load(arquivo) as dados:
            nome = '-'.join(f'{f}{g}' for f,g in re.findall(r'(CG|DG|RT|BDM)(\d+)',str(dados['nome'])))
            if nome not in ['CG1-DG0', 'RT1-DG0']:
                continue
            B = dados['J']
            nv = int(dados['nv'])
            erro = np.max(abs(B-B.T))
            assert np.allclose(B, B.T, rtol=1e-12, atol=1e-12)
            print('Erro de simetria:', nome, erro)
            mask = abs(B) > 1e-12
            fig, ax = plt.subplots(figsize=(5.1, 4.6), layout='constrained')
            ax.spy(mask, markersize=3, color='#19415f', aspect='equal')
            ax.axhline(nv-.5, color='#bd493d', lw=1)
            ax.axvline(nv-.5, color='#bd493d', lw=1)
            ax.xaxis.set_ticks_position('bottom')
            ax.set(title=f'{nome}: J — Operador de Darcy\n{B.shape[0]} × {B.shape[1]}',
                   xlabel='Índice da coluna',
                   ylabel='Índice da linha')
            ax.tick_params(labelsize=11)
            for ext in ['pdf','png']:
                fig.savefig(PASTA/'Figures'/f'operador_J_{nome}.{ext}',dpi=240)
            print(nome, B.shape, int(mask.sum()))
            plt.close(fig)

if __name__ == '__main__':
    plotar()
