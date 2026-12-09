"""Mesmo experimento de darcy.py; ASCoT calcula, este demo exporta os dados.
Executar: bash run.sh demo/comparacao_pares_darcy.py
"""
from darcy import a, b, W, spaces, meshsizes, specifications
from ascot import test_stability, ascot_parameters
from firedrake import COMM_WORLD, TrialFunctions, TestFunctions, assemble
from pathlib import Path
import json
import tempfile
import numpy as np

if COMM_WORLD.size != 1:
    raise RuntimeError("Exportação matricial validada somente em serial.")


def matriz(form):
    """Exportação de montagem Firedrake para figuras; não resolve autovalores."""
    montada = assemble(form, mat_type="aij")
    dense = montada.petscmat.convert("dense")
    valores = dense.getDenseArray().copy()
    dense.destroy()
    return valores


raiz = Path(__file__).resolve().parents[1] / "resultados_analise"
raiz.mkdir(exist_ok=True)
saida = Path(tempfile.mkdtemp(prefix="darcy_ascot_", dir=raiz))
dados = dict(dominio="UnitSquareMesh; diagonal right; sem BC essencial",
             malhas=meshsizes, especificacoes=specifications,
             eps=float(ascot_parameters["eps"]),
             magic_rate=float(ascot_parameters["magic_rate"]),
             only_stable=bool(ascot_parameters["only_stable"]),
             numero_autovalores=int(ascot_parameters["number_of_eigenvalues"]),
             solver_beta=str(ascot_parameters["brezzi_infsup"]["solver"]),
             solver_alpha=str(ascot_parameters["brezzi_coercivity"]["solver"]), pares=[])
print(f"Saída: {saida}", flush=True)
for indice, W_hs in enumerate(spaces):
    result = test_stability((a, b), W, W_hs)  # MESMA chamada de darcy.py.
    par = dict(id=f"par_{indice:02d}", elemento=W_hs[0].ufl_element().shortstr(),
               estavel=bool(result.is_stable()), condicoes={})
    for condicao in result.conditions:
        par["condicoes"][condicao.label] = dict(
            estavel=bool(condicao.is_stable()),
            taxas=[float(t) for t in condicao.decay_rates()],
            constantes=[dict(N=N, h=float(c.h), valor=float(c),
                             reduzida=float(c.reduced_constant()),
                             singular=bool(c.is_singular()),
                             zeros_detectados=int(c.singularities()),
                             valores_retornados=[float(v) for v in c.values])
                        for N, c in zip(meshsizes, condicao.constants)])
    dados["pares"].append(par)
    # Salvar após cada par: rastreabilidade mesmo em uma execução interrompida.
    (saida / "resultados.json").write_text(json.dumps(dados, indent=2, ensure_ascii=False))
    W_h = W_hs[meshsizes.index(4)]
    u, p = TrialFunctions(W_h)
    v, q = TestFunctions(W_h)
    iu, ip = [iset.indices.copy() for iset in W_h.dof_dset.field_ises]
    J = matriz(a(u, v)-b(v, p)-b(u, q))
    M = matriz(W[0](u, v)+W[1](p, q))
    np.savez(saida / f"matrizes_{par['id']}_N4.npz", nome=par['elemento'],
             nv=len(iu), nq=len(ip), J=J, H=J[np.ix_(iu, iu)],
             D=-J[np.ix_(ip, iu)], Mv=M[np.ix_(iu, iu)], Mq=M[np.ix_(ip, ip)])
    print(f"{indice+1}/{len(spaces)} {par['elemento']}: {result}", flush=True)

dados["concluido"] = True
(saida / "resultados.json").write_text(json.dumps(dados, indent=2, ensure_ascii=False))
from plotar_comparacao_darcy import plotar
plotar(saida)
print("Resultados, figuras e tabela exportados.", flush=True)
