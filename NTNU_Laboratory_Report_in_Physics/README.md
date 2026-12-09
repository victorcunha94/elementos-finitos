# Relatório: estabilidade mista de Darcy pelo ASCoT

O documento descreve exclusivamente o experimento de `demo/darcy.py` e
`demo/comparacao_pares_darcy.py`: quadrado unitário, N=2,4,6,8, sem BC essencial,
normas H(div)/L2 e ambas as condições de Brezzi calculadas pelo ASCoT.
Dados: `../monografia/ASCoT_Firedrake/resultados_analise/darcy_ascot_4srxgxm6/`.
São 48 famílias e 11 aprovações pela heurística numérica nas malhas estudadas.

## Compilar

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

## Fontes do relatório

- `Text/0-frontmatter.tex`: título e resumo; autoria e instituição ainda a definir.
- `Text/1-Introduction.tex`: objetivo isotérmico atual.
- `Text/2-Theory.tex`: formulação, núcleos, boa colocação e os dois lápis ASCoT.
- `Text/3-Method.tex`: chamada efetiva, malhas, parâmetros e heurística.
- `Text/4-Results.tex`: resultados da última execução.
- `Text/5-Discussion.tex` e `Text/6-Conclusion.tex`: limites e conclusões.
- `Text/Appendix.tex`: reprodução e referências.
- `Text/Figuras.tex` inclui somente `Text/FigurasASCoT.tex`.

A versão compilada não inclui mais o experimento retangular, suas soluções
físicas, erros, SVD, modos ou constante global gamma. Arquivos antigos de
resultados/figuras permanecem no disco, mas não são incluídos no PDF.
`Text/ResultadosASCoT.tex` é um rascunho anterior não incluído: editar os resultados
em `Text/4-Results.tex`. Não há execução de autovalores própria no comparativo.

Revisão teórica: condições e limites conferidos com o código ASCoT e os livros/
notas locais. O complemento de Schur é uma dedução matemática equivalente,
não um algoritmo adicional executado pelo demo. O lápis da coercividade foi
explicitado; alpha não é a raiz quadrada do autovalor.

Modelo de Vebjørn S. Førde (2022), CC BY 4.0; avisos originais preservados em
main.tex e Code/NTNU-lab.sty. Nenhuma referência numérica foi regenerada nesta revisão.

## Referências de Rognes e Figura 36.1

O capítulo 36 do PDF local Simula.simula.962 e Arnold--Rognes (2009)
foram incorporados à bibliografia e às deduções dos dois lápis.
A reprodução ilustrativa da Figura 36.1 usa o novo demo
`solucao_darcy_rognes.py`, com fontes não nulas e solução manufaturada.
As constantes seguem exclusivamente no ASCoT; somente essa solução física
é calculada por Firedrake/MUMPS. Os dados estão em figura_36_1_fdpx2cn1.
