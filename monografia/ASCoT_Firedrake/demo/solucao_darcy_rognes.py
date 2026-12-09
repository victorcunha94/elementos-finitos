"""Adaptação da Figura 36.1 de Rognes, The FEniCS Book, cap. 36.
Solução física com Firedrake; as constantes continuam a cargo do ASCoT.
Convenção Darcy: u=-grad(p), g=2*pi²*sin(pi*x)*sin(pi*y).
Executar: bash run.sh demo/solucao_darcy_rognes.py
"""
from firedrake import *
from darcy import a, b
from pathlib import Path
import tempfile
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

if COMM_WORLD.size != 1:
    raise RuntimeError('Este demo de visualização é serial.')
raiz = Path(__file__).resolve().parents[1] / 'resultados_analise'
saida = Path(tempfile.mkdtemp(prefix='figura_36_1_', dir=raiz))
campos, resumo = {}, []
for N in [8, 16, 32]:
    mesh = UnitSquareMesh(N, N, diagonal='right')
    x, y = SpatialCoordinate(mesh)
    p_exato = sin(pi*x)*sin(pi*y)
    u_exato = -grad(p_exato)
    g = 2*pi*pi*p_exato
    Q = FunctionSpace(mesh, 'DG', 0)
    for familia in ['CG', 'RT']:
        V = VectorFunctionSpace(mesh, 'CG', 1) if familia == 'CG' else FunctionSpace(mesh, 'RT', 1)
        W_h = V*Q
        u, p = TrialFunctions(W_h)
        v, q = TestFunctions(W_h)
        solucao = Function(W_h)
        solve(a(u, v)-b(v, p)-b(u, q) == -g*q*dx, solucao,
              solver_parameters={'mat_type':'aij', 'ksp_type':'preonly', 'pc_type':'lu',
                                 'pc_factor_mat_solver_type':'mumps', 'mat_mumps_icntl_14':100})
        uh, ph = solucao.subfunctions
        erro_p = sqrt(assemble((ph-p_exato)**2*dx))
        erro_u = sqrt(assemble(inner(uh-u_exato, uh-u_exato)*dx))
        g_proj = Function(Q).project(g)
        conservacao = sqrt(assemble((div(uh)-g_proj)**2*dx))
        assert conservacao < 1e-7
        valores = ph.dat.data_ro[Q.cell_node_map().values[:, 0]].copy()
        resumo.append(dict(par=f'{familia}1-DG0', N=N, erro_p_L2=float(erro_p),
                           erro_u_L2=float(erro_u), erro_conservacao=float(conservacao),
                           p_min=float(valores.min()), p_max=float(valores.max())))
        print(resumo[-1], flush=True)
        if N == 16:
            campos[familia] = valores
            pontos = mesh.coordinates.dat.data_ro.copy()
            celulas = mesh.coordinates.cell_node_map().values.copy()
            np.savez(saida/f'{familia}1_DG0_N16.npz', pontos=pontos, celulas=celulas, pressao=valores)
with (saida/'solucoes.csv').open('w', newline='') as f:
    writer=csv.DictWriter(f, fieldnames=resumo[0]);writer.writeheader();writer.writerows(resumo)
# Mesmos limites de cor para comparar amplitudes, sem suavizar o campo DG0.
tri=mtri.Triangulation(pontos[:,0], pontos[:,1], celulas)
lo=min(0., *(v.min() for v in campos.values()))
hi=max(1., *(v.max() for v in campos.values()))
fig, axes=plt.subplots(2,1,figsize=(6,10),constrained_layout=True)
for ax, familia in zip(axes,['CG','RT']):
    im=ax.tripcolor(tri,facecolors=campos[familia],shading='flat',cmap='viridis',vmin=lo,vmax=hi,
                    edgecolors='gray',linewidth=.12)
    ax.set(xlabel='x',ylabel='y',aspect='equal',title=f'{familia}1-DG0: pressão calculada')
    fig.colorbar(im,ax=ax,label='p_h',shrink=.8)
fig.suptitle('Darcy: comparação inspirada na Figura 36.1 de Rognes\nN=16; pressão exata sin(πx) sin(πy)',fontsize=11)
for ext in ['png','pdf']:fig.savefig(saida/f'comparacao_pressao.{ext}',dpi=220)
plt.close(fig)
print(f'Saída: {saida}')
