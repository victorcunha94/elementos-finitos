# Figuras dos elementos finitos

O script defelement.py usa Symfem localmente e salva as figuras, sem Colab,
IPython ou abertura de janelas. As notas originais estão em defelement_notas_colab.md.

No ambiente firedrake, a partir de monografia:

```bash
python defelement.py
python defelement.py --familia "discontinuous Lagrange" --grau 0
python defelement.py --familia Lagrange --grau 2
python defelement.py --celula quadrilateral --familia Qdiv --grau 0
```

Cada execução cria uma pasta própria em figuras_elementos. Use --saida para
escolher outra raiz. Saídas: graus_de_liberdade.svg/pdf/png, phi_000.svg/pdf/png
(e demais bases), funcoes_base.txt e elemento.json. SVG mantém transparência;
PNG e PDF têm fundo branco. --formatos svg dispensa a conversão CairoSVG.
--variante legendre seleciona a variante quando suportada pela família.

Dependências instaladas no ambiente firedrake nesta tarefa: Symfem 2025.12.0 e
CairoSVG 2.9.1, com suas dependências. Para outro ambiente:

```bash
python -m pip install symfem cairosvg
```

Basix e o pacote homônimo basix não são usados por este script.
O programa não executa instalação automaticamente.

## Convenções e limites

N1div grau 0 no triângulo é RT0 clássico, correspondente ao RT grau 1 do
Firedrake. Qdiv é a família correspondente em quadriláteros. As bases desenhadas
são do elemento de referência do Symfem: sinais, ordem e normalização podem
diferir da base local do Firedrake; a figura não representa uma solução de Darcy.
Não se devem usar funções de base de um único elemento como resultado do teste
inf-sup global.

O Symfem não desenha como gráfico de altura as bases escalares em células 3D.
Nesses casos o script salva o diagrama de DOFs e as expressões; AVISOS.txt e o
campo avisos de elemento.json registram explicitamente a ausência das figuras
de base. Não produz imagens substitutas com interpretação diferente.

Verificados: N1div/0, DG0, Lagrange/1, Lagrange/2 e DG1 em triângulos; Qdiv/0 em
quadriláteros; diagrama e expressões DG1 no prisma, com aviso da limitação 3D.

Fontes:
- https://defelement.org/elements/raviart-thomas.html
- https://symfem.readthedocs.io/en/latest/docs/symfem/finite_element/index.html
