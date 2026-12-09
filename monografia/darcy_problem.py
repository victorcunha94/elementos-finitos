"""Darcy linear: comparação inspirada na Figura 36.1 de Marie E. Rognes.

Executar no ambiente Firedrake: python darcy_problem.py
No livro sigma = grad(p); aqui usamos a convenção de Darcy u = -grad(p).
Este script resolve a solução física. As constantes são calculadas nos demos ASCoT.
"""
from pathlib import Path
from math import sqrt
import firedrake as fd
from firedrake.pyplot import tripcolor
import matplotlib.pyplot as plt

# Parâmetro que pode ser alterado para refinar a malha.
N = 16
saida = Path(__file__).resolve().parent / "resultados_darcy_problem"
saida.mkdir(exist_ok=True)

# Quadrado unitário com diagonais de inclinação positiva, como no capítulo 36.
mesh = fd.UnitSquareMesh(N, N, diagonal="right")
x, y = fd.SpatialCoordinate(mesh)

# Darcy com mu = K = 1:
# u + grad(p) = 0; div(u) = g; p = 0 em toda a fronteira.
p_exata = fd.sin(fd.pi*x)*fd.sin(fd.pi*y)
u_exata = -fd.grad(p_exata)
g = 2*fd.pi**2*p_exata

fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), constrained_layout=True)

for ax, familia, titulo in zip(axes, ["CG", "RT"],
        ["(a) CG1–DG0: pressão oscilatória", "(b) RT1–DG0: aproximação estável"]):
    # CG1 vetorial e RT1 (RT0 clássico), ambos com pressão DG0.
    if familia == "CG":
        V = fd.VectorFunctionSpace(mesh, "CG", 1)
    else:
        V = fd.FunctionSpace(mesh, "RT", 1)
    Q = fd.FunctionSpace(mesh, "DG", 0)
    W = V * Q
    u, p = fd.TrialFunctions(W)
    v, q = fd.TestFunctions(W)

    # Mesmas formas do estudo: a(u,v) = (u,v), b(v,q) = (div(v),q).
    a_darcy = (fd.inner(u, v) - p*fd.div(v) - fd.div(u)*q)*fd.dx
    L_darcy = -g*q*fd.dx

    # p=0 é natural nesta formulação: não se impõe BC essencial à velocidade.
    wh = fd.Function(W)
    fd.solve(a_darcy == L_darcy, wh, solver_parameters={
        "mat_type": "aij", "ksp_type": "preonly", "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps", "mat_mumps_icntl_14": 100,
    })
    uh, ph = wh.subfunctions

    erro_p = sqrt(fd.assemble((ph-p_exata)**2*fd.dx))
    erro_u = sqrt(fd.assemble(fd.inner(uh-u_exata, uh-u_exata)*fd.dx))
    g_dg0 = fd.Function(Q).project(g)
    erro_div = sqrt(fd.assemble((fd.div(uh)-g_dg0)**2*fd.dx))
    print(f"{familia}1-DG0, N={N}: erro L2(p)={erro_p:.8e}, erro L2(u)={erro_u:.8e}")
    print(f"  p mínimo={ph.dat.data_ro.min():.6f}, p máximo={ph.dat.data_ro.max():.6f}")
    print(f"  ||div(u_h) - projeção DG0(g)|| = {erro_div:.3e}")

    # DG0: cor constante por triângulo, sem interpolar/suavizar a pressão.
    # Como na Figura 36.1, as escalas são individuais e omitidas da imagem.
    # Portanto, comparar o padrão espacial, não as amplitudes entre os painéis.
    tripcolor(ph, axes=ax, shading="flat", num_sample_points=2, cmap="jet")
    ax.set_aspect("equal")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    ax.set_title(titulo, fontsize=11)

# Cada execução atualiza essas duas figuras na pasta ao lado deste script.
fig.savefig(saida / "figura_36_1.png", dpi=300)
fig.savefig(saida / "figura_36_1.pdf")
print(f"Figuras salvas em: {saida}")
plt.show()
