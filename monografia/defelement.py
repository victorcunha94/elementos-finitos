# -*- coding: utf-8 -*-
"""Exportar bases e diagramas de graus de liberdade com Symfem, sem notebook.

Adaptado do Colab de @victorcunha94:
https://colab.research.google.com/drive/1-L8bHnHCDAAg3VCkqcuBqVIgi5vEzte7
As notas do arquivo original foram preservadas em defelement_notas_colab.md.

Exemplos:
  python defelement.py                         # RT0 no triângulo
  python defelement.py --familia 'discontinuous Lagrange' --grau 0
  python defelement.py --familia Lagrange --grau 2
  python defelement.py --celula quadrilateral --familia Qdiv --grau 0
  python defelement.py --formatos svg          # dispensa CairoSVG

Symfem N1div grau 0 = RT0 clássico = Firedrake RT grau 1 no triângulo.
"""
import argparse
import json
from pathlib import Path
import re
import tempfile


def DefElement(element, subesp, degree, saida=None,
               formatos=("svg", "pdf", "png"), variante=None):
    """Salvar cada execução em uma pasta própria; retornar seu caminho.

    Usa Symfem localmente, não baixa figuras do site DefElement.
    SVG é sempre preservado; PDF e PNG são convertidos a partir dele.
    """
    try:
        import symfem
    except ImportError as exc:
        raise RuntimeError("Instale a dependência: python -m pip install symfem") from exc
    formatos = set(formatos) | {"svg"}
    if not formatos <= {"svg", "pdf", "png"}:
        raise ValueError("Formatos aceitos: svg, pdf e png.")
    if formatos - {"svg"}:
        try:
            import cairosvg
        except ImportError as exc:
            raise RuntimeError("Instale cairosvg ou use --formatos svg.") from exc

    celula = element.lower()
    opcoes = {"variant": variante} if variante else {}
    elemento = symfem.create_element(celula, subesp, degree, **opcoes)
    funcoes = elemento.get_basis_functions()
    raiz = Path(saida) if saida else Path(__file__).resolve().parent / "figuras_elementos"
    raiz.mkdir(parents=True, exist_ok=True)
    nome = re.sub(r"[^a-zA-Z0-9_-]+", "_", f"{celula}_{subesp}_{degree}")
    pasta = Path(tempfile.mkdtemp(prefix=nome+"_", dir=raiz))

    def converter(svg):
        if "pdf" in formatos:
            cairosvg.svg2pdf(url=str(svg), write_to=str(svg.with_suffix(".pdf")), background_color="white")
        if "png" in formatos:
            cairosvg.svg2png(url=str(svg), write_to=str(svg.with_suffix(".png")), scale=2, background_color="white")

    svg = pasta / "graus_de_liberdade.svg"
    elemento.plot_dof_diagram(str(svg))
    converter(svg)
    linhas = [f"Célula: {celula}; família: {subesp}; grau Symfem: {degree}",
              f"Número de funções de base: {len(funcoes)}", ""]
    avisos = []
    for i, phi in enumerate(funcoes):
        linhas.append(f"phi_{i} = {phi}")
        svg = pasta / f"phi_{i:03d}.svg"
        if elemento.reference.tdim == 3 and phi.is_scalar:
            avisos.append(f"phi_{i}: gráfico escalar 3D não suportado pelo Symfem; expressão preservada.")
            continue
        elemento.plot_basis_function(i, str(svg))
        converter(svg)
    (pasta / "funcoes_base.txt").write_text("\n".join(linhas)+"\n", encoding="utf-8")
    (pasta / "elemento.json").write_text(json.dumps(
        {"celula": celula, "familia": subesp, "grau_symfem": degree,
         "variante": variante, "numero_funcoes": len(funcoes),
         "symfem": symfem.__version__, "formatos": sorted(formatos), "avisos": avisos},
        ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    if avisos:
        (pasta / "AVISOS.txt").write_text("\n".join(avisos)+"\n", encoding="utf-8")
        print(f"AVISO: {len(avisos)} bases escalares 3D sem gráfico; consulte AVISOS.txt.")
    print("\n".join(linhas))
    print(f"Figuras e expressões: {pasta.resolve()}")
    return pasta


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--celula", default="triangle", type=str.lower,
                        choices=["interval", "quadrilateral", "triangle", "prism", "tetrahedron", "hexahedron"])
    parser.add_argument("--familia", default="N1div")
    parser.add_argument("--grau", default=0, type=int)
    parser.add_argument("--variante", default=None)
    parser.add_argument("--saida", type=Path, default=None)
    parser.add_argument("--formatos", nargs="+", choices=["svg", "pdf", "png"], default=["svg", "pdf", "png"])
    args = parser.parse_args()
    if args.grau < 0:
        parser.error("O grau deve ser não negativo.")
    try:
        DefElement(args.celula, args.familia, args.grau, args.saida, args.formatos, args.variante)
    except (RuntimeError, ValueError, NotImplementedError) as exc:
        parser.exit(1, f"Erro ao gerar o elemento: {exc}\n")


if __name__ == "__main__":
    main()
