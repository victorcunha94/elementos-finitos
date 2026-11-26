"""Darcy linear + transporte térmico: referência adimensional, serial.

RTCF1/DQ0/DQ0 em quadrados ortogonais. Sem ASCoT espectral nesta etapa.
Execute: conda activate firedrake; python demo/referencia_linear.py
"""
import argparse
import sys
import csv
from pathlib import Path
import tempfile
import numpy as np

# 1. Parâmetros: K = mu = capacidade térmica = 1.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--n", type=int, default=16, help="células por direção")
parser.add_argument("--dt", type=float, default=0.01)
parser.add_argument("--tempo-final", type=float, default=0.5)
args = parser.parse_args()
# Evita que PETSc interprete as opções próprias deste pequeno exemplo.
sys.argv = [sys.argv[0]]
from firedrake import *
set_log_level(WARNING)
if args.n < 2 or args.dt <= 0 or args.tempo_final <= 0:
    parser.error("Use n >= 2, dt > 0 e tempo-final > 0")
if COMM_WORLD.size != 1:
    raise RuntimeError("Este primeiro experimento foi escrito para execução serial.")

N = args.n
h = 1.0 / N
kappa = 0.01
passos = int(np.ceil(args.tempo_final / args.dt))
dt = args.tempo_final / passos  # alcança exatamente o tempo final

# 2. Quadrado unitário. Marcadores Firedrake: 1 esquerda, 2 direita,
# 3 inferior, 4 superior. DQ0 é o DG0 em quadriláteros.
mesh = UnitSquareMesh(N, N, quadrilateral=True)
V = FunctionSpace(mesh, "RTCF", 1)
Q = FunctionSpace(mesh, "DQ", 0)
W = V * Q
x = SpatialCoordinate(mesh)
n = FacetNormal(mesh)

# 3. Darcy: u + grad(p) = 0; div(u) = 0.
# p=1 à esquerda, p=0 à direita (condições naturais).
# u.n=0 nas paredes inferior/superior (condição essencial em H(div)).
u, p = TrialFunctions(W)
v, q = TestFunctions(W)
a_darcy = (inner(u, v) - p * div(v) - q * div(u)) * dx
L_darcy = -dot(v, n) * ds(1)
bc = DirichletBC(W.sub(0), Constant((0.0, 0.0)), (3, 4))
solucao = Function(W)
solve(a_darcy == L_darcy, solucao, bcs=bc,
      solver_parameters={"ksp_type": "preonly", "pc_type": "lu",
                         "pc_factor_mat_solver_type": "mumps"})
uh, ph = solucao.subfunctions

# Solução exata do Darcy: u=(1,0), p=1-x.
# A pressão DG0 representa sua média por célula, não a função linear inteira.
p_media = Function(Q).interpolate(1.0 - x[0])
erro_u = errornorm(as_vector((1.0, 0.0)), uh, norm_type="L2")
erro_p = errornorm(1.0 - x[0], ph, norm_type="L2")
erro_p_media = np.max(np.abs(ph.dat.data_ro - p_media.dat.data_ro))
norma_div = sqrt(assemble(div(uh)**2 * dx))
assert erro_u < 1e-9 and erro_p_media < 1e-9 and norma_div < 1e-9
assert abs(erro_p - h / np.sqrt(12.0)) < 1e-9

# 4. Energia: dT/dt + div(u_h T) - kappa*Delta(T) = 0.
# T inicial=0, T entrada=1. Fluxo difusivo zero nas outras paredes.
# Na saída, a advecção usa a temperatura do interior.
T = TrialFunction(Q)
s = TestFunction(Q)
T_anterior = Function(Q)  # inicialização em zero
Th = Function(Q, name="Temperatura")

# Upwind nas faces internas; uh tem componente normal contínua.
un = dot(uh("+"), n("+"))
un_mais = 0.5 * (un + abs(un))
un_menos = 0.5 * (un - abs(un))
fluxo_adv = un_mais * T("+") + un_menos * T("-")
adveccao = fluxo_adv * jump(s) * dS + dot(uh, n) * T * s * ds(2)

# Difusão de dois pontos: distância entre centros=h e centro-parede=h/2.
# Esta fórmula é específica desta malha quadrada ortogonal e kappa escalar.
difusao = kappa / h * jump(T) * jump(s) * dS + 2*kappa/h * T*s * ds(1)
a_calor = T*s/dt * dx + adveccao + difusao
L_calor = T_anterior*s/dt * dx - dot(uh, n)*s * ds(1) + 2*kappa/h*s * ds(1)
problema = LinearVariationalProblem(a_calor, L_calor, Th)
solver = LinearVariationalSolver(problema, solver_parameters={
    "ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"})

# 5. Cada execução cria uma pasta nova; não sobrescreve resultados anteriores.
raiz = Path(__file__).resolve().parents[1] / "resultados"
raiz.mkdir(exist_ok=True)
saida = Path(tempfile.mkdtemp(prefix=f"referencia_N{N}_", dir=raiz))
historico = []
for passo in range(1, passos + 1):
    solver.solve()
    Tmin = float(Th.dat.data_ro.min())
    Tmax = float(Th.dat.data_ro.max())
    energia = assemble(Th * dx)
    # Todos os fluxos abaixo são positivos para FORA do domínio.
    fluxo_adv_borda = assemble(dot(uh, n)*ds(1) + dot(uh, n)*Th*ds(2))
    fluxo_dif_borda = assemble(2*kappa/h*(Th-1.0)*ds(1))
    acumulacao = assemble((Th-T_anterior)/dt * dx)
    balanco = acumulacao + fluxo_adv_borda + fluxo_dif_borda
    assert np.all(np.isfinite(Th.dat.data_ro))
    assert Tmin >= -1e-10 and Tmax <= 1.0 + 1e-10
    assert abs(balanco) < 1e-8, f"Balanço térmico: {balanco}"
    historico.append([passo*dt, energia, Tmin, Tmax, fluxo_adv_borda,
                      fluxo_dif_borda, balanco])
    T_anterior.assign(Th)

with (saida / "historico.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["tempo", "integral_T", "Tmin", "Tmax", "fluxo_adv_saida",
                     "fluxo_dif_saida", "residuo_balanco"])
    writer.writerows(historico)

# Centros, pressão e temperatura: dados simples para gráficos posteriores.
xc = Function(Q).interpolate(x[0]).dat.data_ro
yc = Function(Q).interpolate(x[1]).dat.data_ro
np.savetxt(saida / "campos_finais.csv",
           np.column_stack([xc, yc, ph.dat.data_ro, Th.dat.data_ro]),
           delimiter=",", header="x,y,pressao,temperatura", comments="")
print(f"N={N}; passos={passos}; dt={dt:.6g}; kappa={kappa}")
print(f"Erro L2 velocidade: {erro_u:.3e}; norma L2 divergencia: {norma_div:.3e}")
print(f"Erro L2 pressao: {erro_p:.6e}; esperado h/sqrt(12): {h/np.sqrt(12):.6e}")
print(f"Temperatura final: [{Tmin:.6g}, {Tmax:.6g}]")
print(f"Maior residuo do balanco: {max(abs(row[-1]) for row in historico):.3e}")
print(f"Resultados: {saida}")
