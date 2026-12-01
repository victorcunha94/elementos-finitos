"""Seção 6.10: convergência para Poisson com coeficiente variável.

Executar no ambiente Firedrake:
  python convergence_poisson.py --Ns 16 32 64 --degrees 1 2
  python convergence_poisson.py
  python convergence_poisson.py --degrees 1 2 3
  python convergence_poisson.py --quadrature-degree 16 --output resultados_q16

Padrão: N=16,32,64,128,256; graus 1 e 2; triângulos e quadriláteros.
Saídas: CSV, três gráficos PNG e relatório Markdown.
h=1/N segue o enunciado. CG corresponde a P_k em triângulos e Q_k
em quadriláteros. Os resultados só existem após executar com Firedrake.
"""

import argparse
import csv
import math
from pathlib import Path


def uex(x):
    import firedrake as fd
    return fd.sin(2 * fd.pi * x[0]) * fd.sin(2 * fd.pi * x[1])


def mu(x):
    import firedrake as fd
    return 1 + fd.cos(2 * fd.pi * x[0]) * fd.cos(2 * fd.pi * x[1])


# Questão 1: solução de um caso e avaliação dos três erros.
def SolvePoisson(N=16, degree=1, flag_quads=False, quadrature_degree=None):
    """Retorna EL2, EH1 e EInt (normas, não seus quadrados)."""
    import firedrake as fd

    if N < 1 or degree < 1:
        raise ValueError("N e degree devem ser inteiros positivos.")
    msh = fd.RectangleMesh(N, N, 1.0, 1.0, quadrilateral=flag_quads)
    V = fd.FunctionSpace(msh, "CG", degree)
    x = fd.SpatialCoordinate(msh)
    u = fd.TrialFunction(V)
    v = fd.TestFunction(V)

    ue = uex(x)
    coef_mu = mu(x)
    f = -fd.div(coef_mu * fd.grad(ue))
    bc = fd.DirichletBC(V, ue, "on_boundary")

    # Trigonometria não é integrada exatamente por quadratura polinomial.
    # Aumentar qdeg permite verificar a sensibilidade à quadratura.
    qdeg = max(10, 2 * degree + 6) if quadrature_degree is None else quadrature_degree
    dx = fd.dx(degree=qdeg)
    a = fd.inner(coef_mu * fd.grad(u), fd.grad(v)) * dx
    L = f * v * dx

    uh = fd.Function(V, name="u_h")
    opts = {"mat_type": "aij", "ksp_type": "preonly", "pc_type": "lu"}
    fd.solve(a == L, uh, bcs=bc, solver_parameters=opts)

    # Comparar com a expressão exata, não com seu interpolante em V.
    eh = uh - ue
    EL2 = math.sqrt(float(fd.assemble(eh * eh * dx)))
    EH1 = math.sqrt(float(fd.assemble(
        (eh * eh + fd.inner(fd.grad(eh), fd.grad(eh))) * dx
    )))
    # A integral exata é zero: cada seno tem integral zero em [0,1].
    # |integral(eh)| não é a norma L1, que seria integral(|eh|).
    EInt = abs(float(fd.assemble(uh * dx)))
    return EL2, EH1, EInt


def convergence_rate(old, new, h_old, h_new, floor=0.0):
    if min(old, new) <= floor:
        return math.nan
    return math.log(old / new) / math.log(h_old / h_new)


def fmt(value):
    return "--" if not math.isfinite(value) else f"{value:.3f}"


def write_csv(rows, filename):
    with filename.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Questão 3: comparação dos graus e das células.
def plot_errors(rows, output, integral_floor):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = [("EL2", r"$\|u-u_h\|_{L^2(\Omega)}$"),
              ("EH1", r"$\|u-u_h\|_{H^1(\Omega)}$"),
              ("EInt", r"$|\int_\Omega u-\int_\Omega u_h|$")]
    groups = sorted({(r["cell"], r["degree"]) for r in rows})
    for field, ylabel in labels:
        fig, ax = plt.subplots(figsize=(7, 5))
        plotted = False
        for cell, degree in groups:
            # Não substituir zeros por valores artificiais para usar log.
            valid = [r for r in rows if (r["cell"], r["degree"]) == (cell, degree)
                     and r[field] > 0]
            if not valid:
                continue
            plotted = True
            family = "P" if cell == "triangles" else "Q"
            style = "o-" if cell == "triangles" else "s--"
            ax.loglog([r["h"] for r in valid], [r[field] for r in valid],
                      style, label=f"{family}{degree}")
        if field == "EInt":
            ax.axhline(integral_floor, color="gray", linestyle=":",
                       label="limiar indicativo para taxas da integral")
        ax.set_xlabel(r"$h=1/N$")
        ax.set_ylabel(ylabel)
        ax.grid(True, which="both", alpha=0.3)
        if plotted or field == "EInt":
            ax.legend()
        if not plotted:
            ax.text(0.5, 0.5, "Erros nulos: consulte o CSV.",
                    transform=ax.transAxes, ha="center")
        fig.tight_layout()
        fig.savefig(output / f"convergencia_{field}.png", dpi=200)
        plt.close(fig)


# Questão 4: base do relatório, preenchida apenas com dados da execução.
def write_report(rows, output, args):
    lines = [
        "# Exercício computacional 6 — Poisson", "",
        "## Problema e metodologia", "",
        "Resolveu-se -div(mu grad u)=f em [0,1]^2, com u=ue na fronteira,",
        "ue=sin(2*pi*x) sin(2*pi*y), mu=1+cos(2*pi*x) cos(2*pi*y)",
        "e f=-div(mu grad ue), obtido por diferenciação simbólica UFL.",
        "A integral exata de ue é zero.", "",
        f"Refinamentos: {args.Ns}. Graus: {args.degrees}. Células: {args.cells}.",
        "Usou-se CG (P_k em triângulos, Q_k em quadriláteros) e solução por LU.",
        f"Quadratura: {args.quadrature_degree or 'max(10, 2*k+6)'}.",
        "Os erros são integrados contra a expressão exata. EH1 inclui o termo L2.",
        "Taxa = log(E_anterior/E_atual)/log(h_anterior/h_atual).", "",
        "## Resultados", "",
        "| Células | k | N | h | EL2 | taxa L2 | EH1 | taxa H1 | EInt | taxa integral |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        lines.append(
            f"| {r['cell']} | {r['degree']} | {r['N']} | {r['h']:.4e} | "
            f"{r['EL2']:.6e} | {fmt(r['rate_L2'])} | "
            f"{r['EH1']:.6e} | {fmt(r['rate_H1'])} | "
            f"{r['EInt']:.6e} | {fmt(r['rate_Int'])} |"
        )
    lines += ["", "## Observações sobre os resultados", ""]
    for cell, degree in sorted({(r["cell"], r["degree"]) for r in rows}):
        group = [r for r in rows if (r["cell"], r["degree"]) == (cell, degree)]
        last = group[-1]
        decreases = {
            key: all(b[key] < a[key] for a, b in zip(group, group[1:]))
            for key in ["EL2", "EH1"]
        }
        lines.append(
            f"- {cell}, k={degree}: redução em todos os refinamentos: "
            f"L2={'sim' if decreases['EL2'] else 'não'}, "
            f"H1={'sim' if decreases['EH1'] else 'não'}. "
            f"Últimas taxas: L2={fmt(last['rate_L2'])}, H1={fmt(last['rate_H1'])}."
        )
    lines += [
        "",
        "Sob as hipóteses clássicas de regularidade e elipticidade uniforme,",
        "as referências são O(h^(k+1)) em L2 e O(h^k) em H1.",
        "Neste enunciado, mu se aproxima de zero junto a pontos da fronteira.",
        "Portanto, essas estimativas não devem ser aplicadas automaticamente;",
        "as taxas acima são experimentais.", "",
        "O erro da integral não é uma norma: contribuições de sinais opostos",
        "podem se cancelar. A simetria pode produzir valores próximos da",
        "precisão numérica mesmo quando EL2 e EH1 são maiores.",
        f"Taxas da integral envolvendo erros <= {args.integral_floor:.1e}",
        "foram omitidas (--). O limiar é indicativo, não uma estimativa rigorosa",
        "do arredondamento. Taxas acima dele também exigem interpretação.", "",
        "h=1/N segue o enunciado; o diâmetro dos triângulos é sqrt(2)/N.",
        "O fator constante não altera as taxas. A comparação entre células",
        "a N fixo não iguala o número de elementos ou graus de liberdade.",
        "Antes de concluir sobre taxas inesperadas, repetir os casos",
        "relevantes com quadratura maior e comparar os erros.", "",
        "## Gráficos", "",
        "![Erro L2](convergencia_EL2.png)", "",
        "![Erro H1](convergencia_EH1.png)", "",
        "![Erro da integral](convergencia_EInt.png)", "",
        "Fonte: apostila da disciplina, seção 6.10, páginas 67–69.",
    ]
    (output / "relatorio.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--Ns", type=int, nargs="+", default=[16, 32, 64, 128, 256])
    parser.add_argument("--degrees", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--cells", nargs="+", choices=["triangles", "quads"],
                        default=["triangles", "quads"])
    parser.add_argument("--quadrature-degree", type=int, default=None)
    parser.add_argument("--integral-floor", type=float, default=1.0e-12)
    parser.add_argument("--output", type=Path, default=Path("resultados_poisson"))
    args = parser.parse_args()
    args.Ns = sorted(set(args.Ns))
    args.degrees = sorted(set(args.degrees))
    args.cells = list(dict.fromkeys(args.cells))
    if len(args.Ns) < 2 or min(args.Ns) < 1 or min(args.degrees) < 1:
        parser.error("Use pelo menos dois N distintos positivos e graus >= 1.")
    if not math.isfinite(args.integral_floor) or args.integral_floor <= 0:
        parser.error("--integral-floor deve ser positivo e finito.")
    if args.quadrature_degree is not None and args.quadrature_degree < 1:
        parser.error("--quadrature-degree deve ser positivo.")

    import firedrake as fd
    root = fd.COMM_WORLD.rank == 0
    if root:
        args.output.mkdir(parents=True, exist_ok=True)
        print("Célula        k     N         EL2        p         EH1        q"
              "        EInt        r", flush=True)
    rows = []
    # Questão 2: variar N, grau e tipo de célula.
    for cell in args.cells:
        for degree in args.degrees:
            previous = None
            for N in args.Ns:
                EL2, EH1, EInt = SolvePoisson(
                    N, degree, cell == "quads", args.quadrature_degree
                )
                row = dict(cell=cell, degree=degree, N=N, h=1.0/N,
                           EL2=EL2, EH1=EH1, EInt=EInt,
                           rate_L2=math.nan, rate_H1=math.nan, rate_Int=math.nan)
                if previous is not None:
                    for error, rate in [("EL2", "rate_L2"), ("EH1", "rate_H1"),
                                        ("EInt", "rate_Int")]:
                        row[rate] = convergence_rate(
                            previous[error], row[error], previous["h"], row["h"],
                            args.integral_floor if error == "EInt" else 0.0
                        )
                rows.append(row)
                previous = row
                if root:
                    print(
                        f"{cell:12s} {degree:2d} {N:5d} "
                        f"{EL2:11.4e} {fmt(row['rate_L2']):>7s} "
                        f"{EH1:11.4e} {fmt(row['rate_H1']):>7s} "
                        f"{EInt:11.4e} {fmt(row['rate_Int']):>7s}", flush=True
                    )
                    # Preservar progresso a cada caso concluído.
                    write_csv(rows, args.output / "erros_taxas.csv")
    if root:
        plot_errors(rows, args.output, args.integral_floor)
        write_report(rows, args.output, args)
        print(f"\nResultados gravados em: {args.output.resolve()}")


if __name__ == "__main__":
    main()

