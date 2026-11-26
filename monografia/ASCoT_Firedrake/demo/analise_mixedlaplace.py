"""Figuras do teste inf-sup de mixedlaplace.py: CG1/CG1 versus RT1/DG0.

Executar em um processo: python demo/analise_mixedlaplace.py
Álgebra densa apenas para as cinco malhas pequenas do demo original.
"""
from firedrake import *
from firedrake.pyplot import tripcolor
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
    raise RuntimeError("Este demo didático usa matrizes densas em execução serial.")


def matriz_numpy(mat):
    """Cópia densa de uma matriz PETSc; não inverter matrizes explicitamente."""
    dense = mat.convert("dense")
    array = dense.getDenseArray().copy()
    dense.destroy()
    return array


raiz = Path(__file__).resolve().parents[1] / "resultados_analise"
raiz.mkdir(exist_ok=True)
saida = Path(tempfile.mkdtemp(prefix="mixedlaplace_", dir=raiz))
malhas = [2, 4, 6, 8, 10]
eps = ascot_parameters["eps"]  # 1e-5, aplicado a lambda, ANTES da raiz
resumo, espectros, exemplos = [], [], {}

for nome in ("CG1-CG1", "RT1-DG0"):
    for N in malhas:
        mesh = UnitSquareMesh(N, N, diagonal="right")
        if nome == "CG1-CG1":
            V = VectorFunctionSpace(mesh, "CG", 1)
            Q = FunctionSpace(mesh, "CG", 1)
        else:
            V = FunctionSpace(mesh, "RT", 1)
            Q = FunctionSpace(mesh, "DG", 0)
        W = V * Q
        u, p = TrialFunctions(W)
        v, q = TestFunctions(W)

        # Exatamente o teste de Brezzi do ASCoT, com norma H(div) x L2.
        # Não há condições essenciais nem remoção de média da pressão.
        lhs = (inner(u, v) + div(u)*div(v) + div(v)*p + div(u)*q)*dx
        rhs = -p*q*dx
        Ap = assemble(lhs, mat_type="aij").petscmat
        Bp = assemble(rhs, mat_type="aij").petscmat
        # Índices PETSc dos campos, sem supor uma ordenação dos graus de liberdade.
        iu, ip = [iset.indices.copy() for iset in W.dof_dset.field_ises]
        ordem = np.concatenate([iu, ip])
        A = matriz_numpy(Ap)[np.ix_(ordem, ordem)]
        B = matriz_numpy(Bp)[np.ix_(ordem, ordem)]
        Ap.destroy(); Bp.destroy()
        nu, nq = len(iu), len(ip)
        Mv, D, Mq = A[:nu, :nu], A[nu:, :nu], -B[nu:, nu:]

        # Eliminar u de A z=lambda B z dá S p=lambda Mq p:
        # S = D Mv^{-1} D^T. Mv e Mq são positivas definidas.
        # Usamos solve, não inv; B NÃO é invertível.
        X = la.solve(Mv, D.T, assume_a="pos")
        S = D @ X
        S = 0.5*(S+S.T)  # elimina somente assimetria de arredondamento
        valores, modos = la.eigh(S, Mq)  # modos normalizados em L2: p^T Mq p=1
        assert valores.min() > -1e-10
        zeros = abs(valores) < eps
        positivos = valores[~zeros]
        beta = 0.0 if zeros.any() else np.sqrt(valores[0])
        reduzida = np.sqrt(positivos[0]) if len(positivos) else 0.0

        # Verificação 1: espectro completo do lápis original, sem inverter B.
        qz = la.eigvals(A, B)
        finitos = qz[np.isfinite(qz)]
        assert np.max(abs(finitos.imag)) < 1e-8
        np.testing.assert_allclose(np.sort(finitos.real), valores, atol=1e-9, rtol=1e-8)
        infinitos = int(np.count_nonzero(~np.isfinite(qz)))
        assert infinitos == nu

        # Verificação 2: resultado do próprio ASCoT/SLEPc.
        beta_ascot = compute_brezzi_infsup(lambda v,q: div(v)*q*dx,
                                        create_inner_products(["Hdiv", "L2"]), W)
        np.testing.assert_allclose(float(beta_ascot), beta, atol=1e-8, rtol=1e-7)
        np.testing.assert_allclose(beta_ascot.reduced_constant(), reduzida, atol=1e-8, rtol=1e-7)
        assert beta_ascot.singularities() == np.count_nonzero(zeros)

        # Verificação 3: todos os autovetores satisfazem o lápis misto original.
        z = np.vstack([-X @ modos, modos])
        residual = A @ z - (B @ z)*valores[None, :]
        escala = (la.norm(A)+abs(valores)*la.norm(B))*la.norm(z, axis=0)
        erro = float(np.max(la.norm(residual, axis=0)/escala))
        assert erro < 1e-10

        resumo.append([nome, N, np.sqrt(2)/N, nu, nq, nu+nq,
                       int(zeros.sum()), infinitos, float(positivos[0]), beta, reduzida, erro])
        for j, value in enumerate(valores):
            espectros.append([nome, N, j, float(value), int(zeros[j])])
        if N == 4:
            exemplos[nome] = (Q, A, B, valores, modos, nu, infinitos)
            np.savez(saida / f"matrizes_{nome}_N4.npz", A=A, B=B, Mv=Mv, D=D, Mq=Mq,
                     S=S, autovalores=valores, modos_pressao=modos)
        print(f"{nome}, N={N:2}: zeros={zeros.sum()}, beta={beta:.6f}, reduzida={reduzida:.6f}")

with (saida / "resumo.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["par", "N", "hmax", "dofs_u", "dofs_p", "dofs_total", "zeros",
                     "infinitos", "lambda_positivo_min", "beta", "beta_reduzida", "residuo_relativo"])
    writer.writerows(resumo)
with (saida / "autovalores.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["par", "N", "indice", "lambda", "classificado_zero"])
    writer.writerows(espectros)

# Figura 1: blocos e esparsidade; o limiar elimina ruído de montagem.
fig, axes = plt.subplots(2, 2, figsize=(10, 9), constrained_layout=True)
for row, (nome, (_, A, B, _, _, nu, _)) in enumerate(exemplos.items()):
    for col, (letra, matriz) in enumerate((("A", A), ("B", B))):
        ax = axes[row, col]
        ax.spy(abs(matriz) > 1e-12, markersize=1.5)
        ax.axhline(nu-0.5, color="tab:red", linewidth=0.8)
        ax.axvline(nu-0.5, color="tab:red", linewidth=0.8)
        ax.set_title(f"{nome}: {letra}, N=4")
        ax.set_xlabel("grau de liberdade (u | p)")
        ax.set_ylabel("grau de liberdade (u | p)")
fig.savefig(saida / "01_matrizes.png", dpi=180); plt.close(fig)

# Figura 2: apenas autovalores finitos, ordenados. Zeros aparecem em escala linear.
fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
for ax, (nome, (_, _, _, valores, _, _, infinitos)) in zip(axes, exemplos.items()):
    ax.plot(np.arange(1, len(valores)+1), valores, "o", markersize=4)
    ax.axhline(0, color="black", linewidth=0.7)
    ax.set(title=f"{nome}, N=4\n{sum(abs(valores)<eps)} zeros; {infinitos} infinitos omitidos",
           xlabel="índice do autovalor finito", ylabel="λ = β² por modo")
    ax.grid(alpha=0.25)
fig.savefig(saida / "02_espectro.png", dpi=180); plt.close(fig)

# Figura 3: não desenhar beta=0 em eixo vertical logarítmico.
fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
for nome in exemplos:
    dados = np.array([row[2:] for row in resumo if row[0] == nome], dtype=float)
    hs, betas, reduzidas = dados[:, 0], dados[:, 7], dados[:, 8]
    axes[0].plot(hs, betas, "o-", label=nome)
    axes[1].loglog(hs, reduzidas, "o-", label=nome)
for ax, titulo in zip(axes, ("Constante do espaço completo", "Constante reduzida (zeros excluídos)")):
    ax.set(title=titulo, xlabel="h máximo da célula", ylabel="β")
    ax.invert_xaxis(); ax.grid(alpha=0.25); ax.legend()
fig.savefig(saida / "03_constantes.png", dpi=180); plt.close(fig)

# Figura 4: todos os modos nulos CG1/CG1 em N=4 e o menor modo positivo RT/DG.
# A base do núcleo e o sinal dos autovetores não são únicos.
selecionados = []
for nome, (Q, _, _, valores, modos, _, _) in exemplos.items():
    indices = np.flatnonzero(abs(valores)<eps) if nome == "CG1-CG1" else [0]
    for j in indices:
        modo = Function(Q)
        modo.dat.data[:] = modos[:, j]
        selecionados.append((nome, int(j), valores[j], modo))
limite = max(np.max(abs(item[3].dat.data_ro)) for item in selecionados)
fig, axes = plt.subplots(1, len(selecionados), figsize=(5*len(selecionados), 4),
                         constrained_layout=True, squeeze=False)
for ax, (nome, j, valor, modo) in zip(axes[0], selecionados):
    im = tripcolor(modo, axes=ax, cmap="RdBu_r", vmin=-limite, vmax=limite)
    ax.set(title=f"{nome}, modo {j+1}\nλ={valor:.2e}; norma L²=1", xlabel="x", ylabel="y")
    ax.set_aspect("equal")
fig.colorbar(im, ax=list(axes[0]), label="amplitude de pressão (modo, não solução física)")
fig.savefig(saida / "04_modos_pressao.png", dpi=180); plt.close(fig)
print(f"Verificações QZ, resíduos e ASCoT aprovadas em {len(resumo)} casos.")
print(f"Figuras e dados: {saida}")
