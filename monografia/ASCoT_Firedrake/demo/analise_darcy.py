"""Darcy linear RT1/DG0: solução de referência e constantes de estabilidade.

Executar: bash run.sh demo/analise_darcy.py (ambiente firedrake, um processo).
Base: analise_mixedlaplace.py e o bloco Darcy de dg0_sfi_manufat_mms2.py.
Mantém domínio, propriedades e contornos; usa cinco malhas pequenas N x N.
RT1 no Firedrake é RT0 na convenção clássica. Não inclui temperatura.
"""
from firedrake import *
from firedrake.pyplot import tripcolor, tricontourf, triplot
from ascot import (compute_brezzi_infsup, compute_brezzi_coercivity,
                   compute_babuska_infsup, create_inner_products, ascot_parameters)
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
    raise RuntimeError("Demo didático com álgebra densa: executar em um processo.")


def matriz_numpy(form):
    """Montar sem BC: os graus prescritos serão removidos explicitamente."""
    mat = assemble(form, mat_type="aij").petscmat
    dense = mat.convert("dense")
    array = dense.getDenseArray().copy()
    dense.destroy()
    mat.destroy()
    return array


def salvar(fig, nome):
    for extensao in ("png", "pdf"):
        fig.savefig(saida / f"{nome}.{extensao}", dpi=180)
    plt.close(fig)


def plotar_pressao(mesh, ph, p_exato, N):
    """Faixas da solução física, inspiradas nos pressure band-plots do artigo.

    DG0 permanece constante em cada triângulo. O erro é representado em DG1
    para preservar sua variação local, sem suavização entre células.
    """
    from matplotlib.colors import BoundaryNorm, ListedColormap

    p_ref = Function(FunctionSpace(mesh, "CG", 1)).interpolate(p_exato)
    erro = Function(FunctionSpace(mesh, "DG", 1)).interpolate(ph-p_exato)
    erro_rms = sqrt(assemble(erro**2*dx)/(Lx*Ly))
    np.testing.assert_allclose(erro_rms, (mu/K)*U0*(Lx/N)/np.sqrt(18), rtol=1e-9)
    # Mesmos limites para pressão exata e numérica em todas as malhas.
    niveis = np.linspace(p_R, p_R+(mu/K)*U0*Lx, 9)
    cores = plt.get_cmap("viridis", len(niveis)-1)
    norma_cor = BoundaryNorm(niveis, cores.N)
    # Os DOFs de DG1 podem ser internos à célula: seus valores não são
    # necessariamente os extremos. Avaliar p_h-p_exato nos vértices locais.
    vertices = mesh.coordinates.dat.data_ro[mesh.coordinates.cell_node_map().values]
    p_celula = ph.dat.data_ro[ph.function_space().cell_node_map().values[:, 0]]
    erro_vertices = p_celula[:, None] - (p_R+(mu/K)*U0*(Lx-vertices[:, :, 0]))
    limite_erro = float(np.max(abs(erro_vertices)))*(1+1e-12)
    np.testing.assert_allclose(limite_erro, 2*(mu/K)*U0*Lx/(3*N), rtol=1e-9)
    niveis_erro = np.linspace(-limite_erro, limite_erro, 13)

    def desenhar_malha(ax):
        triplot(mesh, axes=ax,
                interior_kw={"edgecolors": "black", "linewidths": .35, "alpha": .45},
                boundary_kw={"edgecolors": "black", "linewidths": .7})
        ax.set(xlabel="x", ylabel="y", xlim=(0, Lx), ylim=(0, Ly), aspect="equal")

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
    tricontourf(p_ref, levels=niveis, axes=axes[0], cmap=cores, norm=norma_cor)
    im = tripcolor(ph, axes=axes[1], shading="flat", num_sample_points=2,
                   cmap=cores, norm=norma_cor)
    ie = tricontourf(erro, levels=niveis_erro, axes=axes[2], cmap="RdBu_r")
    for ax, titulo in zip(axes, ("Pressão exata", "Pressão calculada (DG0)", "Erro p_h − p_exato")):
        desenhar_malha(ax)
        ax.set_title(titulo)
    fig.colorbar(im, ax=list(axes[:2]), ticks=niveis[::2], label="pressão; faixas comuns", shrink=.7)
    fig.colorbar(ie, ax=axes[2], label="erro pontual", shrink=.7)
    fig.suptitle(f"Darcy RT1/DG0, N={N}; solução física e erro RMS={erro_rms:.3f}")
    salvar(fig, f"05_pressao_faixas_N{N}")

    # Faixas alternadas em preto e branco, como a apresentação do artigo.
    cores_pb = ListedColormap(["white", "#222222"]*4)
    norma_pb = BoundaryNorm(niveis, cores_pb.N)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
    tricontourf(p_ref, levels=niveis, axes=axes[0], cmap=cores_pb, norm=norma_pb)
    im = tripcolor(ph, axes=axes[1], shading="flat", num_sample_points=2,
                   cmap=cores_pb, norm=norma_pb)
    for ax, titulo in zip(axes, ("Pressão exata", "Pressão calculada (DG0)")):
        desenhar_malha(ax)
        ax.set_title(titulo)
    fig.colorbar(im, ax=list(axes), ticks=niveis, label="intervalos de pressão", shrink=.8)
    fig.suptitle(f"Pressure band-plot de Darcy, N={N}; 8 faixas, sem suavização de DG0")
    salvar(fig, f"06_pressao_bandas_pb_N{N}")

    # Guardar o campo físico com sua associação explícita a cada triângulo.
    np.savez(saida / f"pressao_N{N}.npz",
             coordenadas=mesh.coordinates.dat.data_ro,
             triangulos=mesh.coordinates.cell_node_map().values,
             pressao_por_celula=ph.dat.data_ro[ph.function_space().cell_node_map().values[:, 0]],
             niveis_pressao=niveis, N=N, Lx=Lx, Ly=Ly,
             p_R=p_R, mu=mu, K=K, U0=U0)


# Parâmetros do bloco Darcy do arquivo de origem (rho=1 torna c simétrica).
Lx, Ly = 670.56, 365.76
mu, K, rho = 1.0, 1.0, 1.0
U0, p_R = 1.0, 0.0
malhas = [2, 4, 6, 8, 10]
# Limiar aplicado a lambda=beta², não a beta. 1e-5 apagaria um modo físico.
eps = 1e-12
raiz = Path(__file__).resolve().parents[1] / "resultados_analise"
raiz.mkdir(exist_ok=True)
saida = Path(tempfile.mkdtemp(prefix="darcy_", dir=raiz))
resumo, espectros = [], []

for N in malhas:
    mesh = RectangleMesh(N, N, Lx, Ly, diagonal="right")
    V = FunctionSpace(mesh, "RT", 1)
    Q = FunctionSpace(mesh, "DG", 0)
    W = V * Q
    u, p = TrialFunctions(W)
    v, q = TestFunctions(W)
    # RectangleMesh: esquerda=1, direita=2, fundo=3, topo=4.
    # Em RT, DirichletBC restringe os momentos da componente normal.
    bc_zero = DirichletBC(W.sub(0), Constant((0.0, 0.0)), (1, 3, 4))
    bc_fluxo = DirichletBC(W.sub(0), Constant((U0, 0.0)), (1, 3, 4))
    c = ((mu/K)*inner(u, v) - p*div(v) - div(rho*u)*q)*dx
    norma = (inner(u, v) + div(u)*div(v) + p*q)*dx

    # J é o operador físico; M contém as normas H(div) e L2.
    iu, ip = [iset.indices.copy() for iset in W.dof_dset.field_ises]
    livres_u = np.setdiff1d(np.arange(V.dim()), bc_zero.nodes)
    ordem = np.concatenate([iu[livres_u], ip])
    J = matriz_numpy(c)[np.ix_(ordem, ordem)]
    M = matriz_numpy(norma)[np.ix_(ordem, ordem)]
    nu, nq = len(livres_u), Q.dim()
    H = J[:nu, :nu]                     # (mu/K)*(u,v), NÃO a norma H(div)
    D = -J[nu:, :nu]                    # rho=1: (div(u),q)
    Mv, Mq = M[:nu, :nu], M[nu:, nu:]
    np.testing.assert_allclose(J, J.T, atol=1e-12)

    # 1. Inf-sup de Brezzi: sup em velocidade, inf em pressão.
    X = la.solve(Mv, D.T, assume_a="pos")
    S = D @ X
    valores, modos = la.eigh(0.5*(S+S.T), Mq)
    assert valores.min() > -eps
    zeros = abs(valores) < eps
    beta = 0.0 if zeros.any() else np.sqrt(valores[0])
    beta_reduzida = np.sqrt(valores[~zeros][0])

    # Verificação por SVD ponderada: Mv=Lv Lv^T, Mq=Lq Lq^T.
    Lv, Lq = la.cholesky(Mv, lower=True), la.cholesky(Mq, lower=True)
    B = la.solve_triangular(Lq, D, lower=True)
    B = la.solve_triangular(Lv, B.T, lower=True).T
    np.testing.assert_allclose(la.svdvals(B)[::-1]**2, valores, atol=1e-12, rtol=1e-8)
    assert not zeros.any(), "RT0/DG0 com saída de pressão não deve ter núcleo de pressão."

    # 2. Inf-sup GLOBAL: válido por autovalores de (J,M) porque J é simétrica.
    theta = la.eigh(J, M, eigvals_only=True)
    gamma = float(np.min(abs(theta)))
    L = la.cholesky(M, lower=True)
    Jn = la.solve_triangular(L, J, lower=True)
    Jn = la.solve_triangular(L, Jn.T, lower=True).T
    np.testing.assert_allclose(gamma, la.svdvals(Jn)[-1], atol=1e-12, rtol=1e-7)

    # 3. Coercividade no núcleo: div(RT0) está em DG0, logo div(z)=0 em ker(D).
    Z = la.null_space(D)
    alpha = float(la.eigh(Z.T @ H @ Z, Z.T @ Mv @ Z, eigvals_only=True)[0])
    np.testing.assert_allclose(alpha, mu/K, atol=1e-10)

    # Lápis auxiliar do ASCoT: A z=lambda B0 z. Não confundir A com J.
    A = np.block([[Mv, D.T], [D, np.zeros((nq, nq))]])
    B0 = np.zeros_like(A)
    B0[nu:, nu:] = -Mq
    qz = la.eigvals(A, B0)
    finitos = qz[np.isfinite(qz)]
    assert len(finitos) == nq and np.max(abs(finitos.imag)) < 1e-9
    np.testing.assert_allclose(np.sort(finitos.real), valores, atol=1e-11, rtol=1e-7)
    z = np.vstack([-X @ modos, modos])
    r = A @ z - (B0 @ z)*valores
    escala = (la.norm(A)+abs(valores)*la.norm(B0))*la.norm(z, axis=0)
    residuo = float(np.max(la.norm(r, axis=0)/escala))
    assert residuo < 1e-10

    # Comparar constante com ASCoT. Seu lápis inclui lambdas=1 de contorno,
    # que não alteram o mínimo aqui (beta²<1). Não comparar suas multiplicidades.
    eps_antigo = ascot_parameters["eps"]
    solver_antigo = ascot_parameters["brezzi_infsup"]["solver"]
    try:
        ascot_parameters["eps"] = eps
        ascot_parameters["brezzi_infsup"]["solver"] = "lapack"
        beta_ascot = compute_brezzi_infsup(
            lambda v, q: div(v)*q*dx, create_inner_products(["Hdiv", "L2"]), W, bc=bc_zero)
        np.testing.assert_allclose(float(beta_ascot), beta, atol=1e-10, rtol=1e-7)
        # Valor publicado vem do ASCoT; o cálculo anterior é verificação.
        beta = float(beta_ascot)
        beta_reduzida = float(beta_ascot.reduced_constant())
    finally:
        ascot_parameters["eps"] = eps_antigo
        ascot_parameters["brezzi_infsup"]["solver"] = solver_antigo

    # As outras constantes publicadas também vêm do ASCoT.
    normas = create_inner_products(["Hdiv", "L2"])
    eps_antigo = ascot_parameters["eps"]
    solver_alpha = ascot_parameters["brezzi_coercivity"]["solver"]
    solver_gamma = ascot_parameters["babuska"]["solver"]
    try:
        ascot_parameters["eps"] = eps
        ascot_parameters["brezzi_coercivity"]["solver"] = "lapack"
        ascot_parameters["babuska"]["solver"] = "lapack"
        alpha_ascot = compute_brezzi_coercivity(
            (lambda v, u: (mu/K)*inner(u, v)*dx,
             lambda v, q: div(v)*q*dx), normas[0], W, bc=bc_zero)
        gamma_ascot = compute_babuska_infsup(
            lambda V, U: ((mu/K)*inner(U[0], V[0])-U[1]*div(V[0])
                          -div(U[0])*V[1])*dx,
            lambda V, U: normas[0](V[0], U[0])+normas[1](V[1], U[1]),
            W, bc=bc_zero)
        np.testing.assert_allclose(float(alpha_ascot), alpha, atol=1e-10, rtol=1e-7)
        np.testing.assert_allclose(float(gamma_ascot), gamma, atol=1e-10, rtol=1e-7)
        alpha, gamma = float(alpha_ascot), float(gamma_ascot)
    finally:
        ascot_parameters["eps"] = eps_antigo
        ascot_parameters["brezzi_coercivity"]["solver"] = solver_alpha
        ascot_parameters["babuska"]["solver"] = solver_gamma

    # Solução física independente do teste espectral: u=(1,0), p=Lx-x.
    x = SpatialCoordinate(mesh)
    p_exato = p_R + (mu/K)*U0*(Lx-x[0])
    normal = FacetNormal(mesh)
    carga = -Constant(p_R)*dot(v, normal)*ds(2) + Constant(0.0)*q*dx
    wh = Function(W)
    solve(c == carga, wh, bcs=bc_fluxo,
          solver_parameters={"ksp_type": "preonly", "pc_type": "lu",
                             "pc_factor_mat_solver_type": "mumps"})
    uh, ph = wh.subfunctions
    p_medio = Function(Q).project(p_exato)
    erro_u = sqrt(assemble(inner(uh-as_vector((U0, 0.0)), uh-as_vector((U0, 0.0)))*dx)/(Lx*Ly))
    erro_p_proj = sqrt(assemble((ph-p_medio)**2*dx)/(Lx*Ly))
    erro_p = sqrt(assemble((ph-p_exato)**2*dx)/(Lx*Ly))
    erro_div = sqrt(assemble(div(uh)**2*dx)/(Lx*Ly))
    erro_p_previsto = (mu/K)*U0*(Lx/N)/np.sqrt(18.0)  # variância de x no triângulo
    assert erro_u < 1e-9 and erro_p_proj < 1e-8 and erro_div < 1e-10
    np.testing.assert_allclose(erro_p, erro_p_previsto, rtol=1e-9, atol=1e-9)
    # Conservação global e fluxo nas quatro fronteiras.
    fluxos = [float(assemble(dot(uh, normal)*ds(i))) for i in (1, 2, 3, 4)]
    np.testing.assert_allclose(fluxos, [-U0*Ly, U0*Ly, 0, 0], atol=1e-8)

    if N in (4, 10):
        plotar_pressao(mesh, ph, p_exato, N)

    h = np.hypot(Lx, Ly)/N
    resumo.append([N, h, nu, nq, len(bc_zero.nodes), int(zeros.sum()), valores[0],
                   beta, beta_reduzida, gamma, alpha, residuo,
                   erro_u, erro_p_proj, erro_p, erro_div])
    espectros.extend([[N, i, value] for i, value in enumerate(valores)])
    print(f"N={N:2}: beta={beta:.9e}, gamma={gamma:.9e}, alpha={alpha:.6f}, "
          f"zeros={zeros.sum()}, erro_p={erro_p:.6e}")
    if N == 4:
        exemplo = (mesh, Q, J, Mv, D, Mq, valores, modos, theta, nu)
        np.savez(saida / "matrizes_N4.npz", J=J, M=M, H=H, Mv=Mv, D=D, Mq=Mq,
                 S=S, A=A, B=B0, autovalores=valores, modos_pressao=modos,
                 autovalores_globais=theta, indices_livres=ordem,
                 Lx=Lx, Ly=Ly, mu=mu, K=K, rho=rho, eps=eps)

with (saida / "resumo.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["N", "hmax", "dofs_u_livres", "dofs_p", "dofs_restritos", "zeros",
                     "lambda_min", "beta", "beta_reduzida", "gamma_global", "alpha_kernel",
                     "residuo_espectral", "erro_u_rms", "erro_p_projecao_rms", "erro_p_rms", "erro_div_rms"])
    writer.writerows(resumo)
with (saida / "autovalores.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["N", "indice", "lambda"])
    writer.writerows(espectros)

mesh, Q, J, Mv, D, Mq, valores, modos, theta, nu = exemplo
fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
for ax, nome, mat in zip(axes.flat, ("J: operador de Darcy", "Mv: norma H(div)",
                                    "D: divergência", "Mq: norma L²"), (J, Mv, D, Mq)):
    ax.spy(abs(mat) > 1e-12, markersize=2)
    ax.set(title=nome, xlabel="coluna", ylabel="linha")
axes[0, 0].axhline(nu-.5, color="tab:red", lw=.8)
axes[0, 0].axvline(nu-.5, color="tab:red", lw=.8)
fig.suptitle("RT1/DG0, N=4; somente graus livres")
salvar(fig, "01_matrizes")

fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
axes[0].semilogy(np.arange(1, len(valores)+1), valores, "o")
axes[0].set(title="Brezzi: S p = λ Mq p", xlabel="índice", ylabel="λ (β² por modo)")
axes[1].plot(np.arange(1, len(theta)+1), theta, ".")
axes[1].axhline(0, color="black", lw=.7)
axes[1].set_yscale("symlog", linthresh=1e-6)
axes[1].set_ylim(3*theta.min(), 3*theta.max())
axes[1].set(title="Darcy completo: J z = θ M z", xlabel="índice", ylabel="θ (com sinal)")
for ax in axes: ax.grid(alpha=.25)
salvar(fig, "02_espectro")

r = np.array(resumo)
fig, axes = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)
for ax, coluna, titulo in zip(axes, (7, 9, 10), ("βh: par velocidade–pressão", "γh: Darcy completo", "αh: coercividade no núcleo")):
    ax.plot(r[:, 1], r[:, coluna], "o-")
    ax.set(title=titulo, xlabel="h máximo", ylabel="constante", ylim=(0, 1.12*max(r[:, coluna])))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2), useOffset=False)
    ax.invert_xaxis(); ax.grid(alpha=.25)
salvar(fig, "03_constantes")

fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
limite = float(np.max(abs(modos[:, :2])))
for j, ax in enumerate(axes):
    modo = Function(Q)
    modo.dat.data[:] = modos[:, j]
    im = tripcolor(modo, axes=ax, cmap="RdBu_r", vmin=-limite, vmax=limite)
    ax.set(title=f"Modo de pressão {j+1}; λ={valores[j]:.3e}", xlabel="x", ylabel="y")
    ax.set_aspect("equal")
    fig.colorbar(im, ax=ax, label="amplitude; norma L² = 1")
fig.suptitle("Autovetores do teste de Brezzi; não são a solução física")
salvar(fig, "04_modos_pressao")

print(f"Verificações de solução, fluxo, núcleo, SVD, QZ, resíduos e ASCoT aprovadas: {len(malhas)} malhas.")
print(f"Figuras e dados: {saida}")
