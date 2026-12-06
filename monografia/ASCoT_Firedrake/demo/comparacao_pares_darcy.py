"""Comparar pares de Darcy com a mesma norma H(div) x L2 e contornos.

Executar em serial: bash run.sh demo/comparacao_pares_darcy.py
Base algébrica: analise_darcy.py. Não resolve temperatura nem altera ASCoT.
"""
from firedrake import *
from ascot import compute_brezzi_infsup, create_inner_products, ascot_parameters
from pathlib import Path
import csv
import tempfile
import numpy as np
import scipy.linalg as la
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

set_log_level(WARNING)
if COMM_WORLD.size != 1:
    raise RuntimeError("Este demo usa matrizes densas: executar em serial.")


def matriz(form):
    A = assemble(form, mat_type="aij").petscmat
    dense = A.convert("dense")
    array = dense.getDenseArray().copy()
    dense.destroy()
    A.destroy()
    return array


# Mesmos domínio, malhas e norma de analise_darcy.py.
Lx, Ly = 670.56, 365.76
malhas = [2, 4, 6, 8, 10]
pares = [
    ("RT1–DG0", "RT", 1, "DG", 0),
    ("RT2–DG1", "RT", 2, "DG", 1),
    ("BDM1–DG0", "BDM", 1, "DG", 0),
    ("Taylor–Hood: CG2–CG1", "CG", 2, "CG", 1),
    ("CG1–CG1", "CG", 1, "CG", 1),
    ("CG1–DG0", "CG", 1, "DG", 0),
    ("RT1–DG1", "RT", 1, "DG", 1),
]
# Mesmo limiar em lambda=beta² do demo original; conferir também por SVD.
eps = 1e-12
raiz = Path(__file__).resolve().parents[1] / "resultados_analise"
raiz.mkdir(exist_ok=True)
saida = Path(tempfile.mkdtemp(prefix="pares_darcy_", dir=raiz))
print(f"Saída: {saida}", flush=True)
resumo = []

for nome, familia_v, grau_v, familia_q, grau_q in pares:
    for N in malhas:
        mesh = RectangleMesh(N, N, Lx, Ly, diagonal="right")
        V = (VectorFunctionSpace(mesh, "CG", grau_v) if familia_v == "CG"
             else FunctionSpace(mesh, familia_v, grau_v))
        Q = FunctionSpace(mesh, familia_q, grau_q)
        W = V * Q
        u, p = TrialFunctions(W)
        v, q = TestFunctions(W)
        # ASCoT é o cálculo principal. O bloco matricial abaixo verifica seus
        # resultados por outro método e exporta dados para as figuras.
        if familia_v == "CG":
            bcs = [DirichletBC(W.sub(0).sub(0), 0, 1),
                   DirichletBC(W.sub(0).sub(1), 0, (3, 4))]
        else:
            bcs = [DirichletBC(W.sub(0), Constant((0., 0.)), (1, 3, 4))]
        numero_anterior = ascot_parameters["number_of_eigenvalues"]
        eps_anterior = ascot_parameters["eps"]
        solver_anterior = ascot_parameters["brezzi_infsup"]["solver"]
        try:
            ascot_parameters["number_of_eigenvalues"] = W.dim()
            ascot_parameters["eps"] = eps
            ascot_parameters["brezzi_infsup"]["solver"] = "lapack"
            constante = compute_brezzi_infsup(
                lambda v, q: div(v)*q*dx,
                create_inner_products(["Hdiv", "L2"]), W, bc=bcs)
        finally:
            ascot_parameters["number_of_eigenvalues"] = W.dim()
            ascot_parameters["number_of_eigenvalues"] = numero_anterior
            ascot_parameters["eps"] = eps_anterior
            ascot_parameters["brezzi_infsup"]["solver"] = solver_anterior
        # Perturbações: u.n=0 na esquerda, fundo e topo; saída de pressão à direita.
        # CG: não prescrever a componente tangencial (isso mudaria o problema).
        if familia_v == "CG":
            nos_x = DirichletBC(V.sub(0), 0, 1).nodes
            nos_y = DirichletBC(V.sub(1), 0, (3, 4)).nodes
            restritos = np.union1d(2*nos_x, 2*nos_y+1)
        else:
            restritos = DirichletBC(V, Constant((0., 0.)), (1, 3, 4)).nodes
        livres = np.setdiff1d(np.arange(V.dim()), restritos)
        iu, ip = [iset.indices.copy() for iset in W.dof_dset.field_ises]
        ordem = np.concatenate([iu[livres], ip])
        M = matriz((inner(u, v)+div(u)*div(v)+p*q)*dx)[np.ix_(ordem, ordem)]
        C = matriz((div(u)*q+p*div(v))*dx)[np.ix_(ordem, ordem)]
        nv, nq = len(livres), Q.dim()
        Mv, Mq, D = M[:nv, :nv], M[nv:, nv:], C[nv:, :nv]
        if N == 4:
            H = matriz(inner(u, v)*dx)[np.ix_(iu[livres], iu[livres])]
            J = np.block([[H, -D.T], [-D, np.zeros((nq, nq))]])
            np.testing.assert_allclose(J, J.T, atol=1e-12)
            np.savez(saida / f"matrizes_{familia_v}{grau_v}_{familia_q}{grau_q}_N4.npz",
                     J=J, H=H, Mv=Mv, Mq=Mq, D=D, nv=nv, nq=nq, nome=nome)
        # Controle independente dos índices de componentes e do contorno:
        # cada base livre tem traço normal nulo nos lados prescritos.
        n = FacetNormal(mesh)
        T = matriz(dot(u, n)*dot(v, n)*(ds(1)+ds(3)+ds(4)))
        np.testing.assert_allclose(T[np.ix_(iu[livres], iu[livres])], 0, atol=1e-10)

        X = la.solve(Mv, D.T, assume_a="pos")
        S = D @ X
        valores, modos = la.eigh((S+S.T)/2, Mq)
        assert valores[0] > -eps
        nulos_verificacao = int(np.count_nonzero(valores <= eps))
        nulos = int(constante.singularities())
        assert nulos == nulos_verificacao
        positivos = valores[valores > eps]
        beta = float(constante)
        np.testing.assert_allclose(beta, 0.0 if nulos else np.sqrt(valores[0]), atol=1e-10, rtol=1e-7)
        reduzida = float(constante.reduced_constant())
        np.testing.assert_allclose(reduzida, np.sqrt(positivos[0]), atol=1e-10, rtol=1e-7)
        # Se nq>nv, SVD retorna só min(nq,nv) valores: completar os zeros.
        Lv, Lq = la.cholesky(Mv, lower=True), la.cholesky(Mq, lower=True)
        B = la.solve_triangular(Lq, D, lower=True)
        B = la.solve_triangular(Lv, B.T, lower=True).T
        sv = la.svdvals(B)
        sv2 = np.sort(np.concatenate([sv**2, np.zeros(max(0, nq-nv))]))
        np.testing.assert_allclose(valores, sv2, atol=1e-12, rtol=1e-7)
        # Rank relativo de SVD, independente do corte absoluto em lambda.
        tol_rank = max(B.shape)*np.finfo(float).eps*sv[0]
        nulos_svd = nq-int(np.count_nonzero(sv > tol_rank))
        assert nulos == nulos_svd, "Rever tolerância: núcleo e modo pequeno se confundem."
        r = S @ modos-(Mq @ modos)*valores
        residuo = float(np.max(la.norm(r, axis=0) /
            ((la.norm(S)+abs(valores)*la.norm(Mq))*la.norm(modos, axis=0))))
        assert residuo < 1e-10
        # Controle negativo exato: div(RT1) = DG0, então os outros 2 modos
        # DG1 por triângulo são invisíveis à divergência.
        if familia_v == "RT" and grau_v == 1 and grau_q == 1:
            assert nulos == 4*N*N
        if familia_v in ("RT", "BDM") and not (grau_v == 1 and grau_q == 1):
            assert nulos == 0
        h = float(np.hypot(Lx/N, Ly/N))
        resumo.append(dict(metodo="ASCoT compute_brezzi_infsup", par=nome, N=N, h=h, nv=nv, nq=nq, beta=beta,
                           beta_reduzida=reduzida, nulos=nulos, residuo=residuo))
        np.savez(saida / f"espectro_{familia_v}{grau_v}_{familia_q}{grau_q}_N{N}.npz",
                 autovalores=valores, valores_singulares=sv, eps=eps)
        print(f"{nome:24} N={N:2} beta={beta:.8g} beta+={reduzida:.8g} nulos={nulos}", flush=True)

with (saida / "resumo.csv").open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=resumo[0].keys())
    writer.writeheader()
    writer.writerows(resumo)

plt.rcParams.update({"font.size": 12})
cores = plt.get_cmap("tab10").colors
marcas = ["o", "s", "^", "D", "v", "P", "X"]
for campo, arquivo, titulo in [
    ("beta", "01_comparacao_inf_sup", "Darcy: constante inf-sup dos pares"),
    ("beta_reduzida", "02_comparacao_reduzida", "Menor valor positivo\n(núcleo excluído)"),
]:
    fig, ax = plt.subplots(figsize=(7, 9), constrained_layout=True)
    for i, (nome, *_) in enumerate(pares):
        dados = [r for r in resumo if r["par"] == nome]
        tem_nucleo = any(r["nulos"] for r in dados)
        rotulo = nome + (" [núcleo de pressão]" if tem_nucleo else "")
        ax.plot([r["h"] for r in dados], [r[campo] for r in dados],
                color=cores[i], marker=marcas[i], markersize=10-i*.6,
                markerfacecolor="none", linewidth=1.6, linestyle="--" if tem_nucleo else "-",
                label=rotulo)
    ax.set_xscale("log")
    ax.set(xlabel="h — diâmetro máximo do triângulo\nRefinamento →",
           ylabel=r"$\beta_h$" if campo == "beta" else r"$\beta_h^{+}$",
           title=titulo)
    ax.invert_xaxis()
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    ax.set_ylim(bottom=-.00012 if campo == "beta" else 0)
    ax.grid(True, which="both", alpha=.25)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.16), ncol=1, fontsize=10)
    fig.suptitle(r"Normas $H(\mathrm{div})\times L^2$", fontsize=12)
    for ext in ("png", "pdf"):
        fig.savefig(saida / f"{arquivo}.{ext}", dpi=220)
    plt.close(fig)
print("Verificações de espectro, SVD, resíduo e contorno concluídas.")

# Figuras individuais das quatro matrizes para todos os pares.
from plotar_matrizes_pares import plotar
plotar(saida)
