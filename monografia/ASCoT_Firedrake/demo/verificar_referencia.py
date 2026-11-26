"""Verifica o demo contra um balanço de volumes finitos 1D independente.

A solução do caso proposto é uniforme em y. A referência monta diretamente
os balanços por célula, sem Firedrake/UFL. Não é solução exata da EDP contínua.
"""
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.linalg import lu_factor, lu_solve

raiz = Path(__file__).resolve().parents[1]
for N in (4, 8, 16):
    resultado = subprocess.run(
        [sys.executable, str(raiz / "demo/referencia_linear.py"), "--n", str(N)],
        capture_output=True, text=True, check=True)
    print(resultado.stdout, end="")
    pasta = Path(next(l.split(": ", 1)[1] for l in resultado.stdout.splitlines()
                      if l.startswith("Resultados:")))
    campos = np.genfromtxt(pasta / "campos_finais.csv", delimiter=",", names=True)
    h, dt, kappa = 1/N, 0.01, 0.01
    A = np.eye(N) / dt
    fonte = np.zeros(N)
    for i in range(N):
        A[i, i] += 1/h  # advecção para a direita
        if i == 0:
            fonte[i] += 1/h
        else:
            A[i, i-1] -= 1/h
        if i == 0:  # entrada térmica a meia célula do centro
            A[i, i] += 2*kappa/h**2
            fonte[i] += 2*kappa/h**2
        else:
            A[i, i] += kappa/h**2
            A[i, i-1] -= kappa/h**2
        if i < N-1:
            A[i, i] += kappa/h**2
            A[i, i+1] -= kappa/h**2
    lu = lu_factor(A)
    T = np.zeros(N)
    for _ in range(50):
        T = lu_solve(lu, T/dt + fonte)
    indices = np.rint(campos["x"]/h - 0.5).astype(int)
    erro = np.max(abs(campos["temperatura"] - T[indices]))
    np.testing.assert_allclose(campos["temperatura"], T[indices], atol=1e-10, rtol=1e-10)
    print(f"PASS N={N}: diferença máxima Firedrake/volumes finitos 1D = {erro:.3e}")
print("3/3 malhas verificadas")
