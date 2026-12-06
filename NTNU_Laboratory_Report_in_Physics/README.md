# Relatório do estudo de Darcy com acoplamento térmico

Estrutura inicial em português, preservando a classe elsarticle e o layout de duas colunas do modelo NTNU. A versão atual contém a teoria e os resultados verificados de Darcy linear RT1/DG0. O acoplamento térmico permanece como etapa futura.

## Compilar

Na pasta do projeto:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

Requer pdfLaTeX, latexmk, Biber e os pacotes TeX do modelo (disponíveis no ambiente validado). Não requer shell-escape nem ambiente conda. Alternativa: pdflatex main.tex, biber main, pdflatex main.tex, pdflatex main.tex.

O arquivo gerado é main.pdf. No editor, selecione main.tex como documento principal e pdfLaTeX com Biber para a bibliografia.

## Onde editar

- Text/0-frontmatter.tex: título, autoria, instituição e resumo.
- Text/1-Introduction.tex: contexto, objetivo e perguntas.
- Text/2-Theory.tex: equações, formulação mista e estabilidade.
- Text/3-Method.tex: casos, implementação e verificações.
- Text/4-Results.tex: resultados e exemplos comentados para inserir figuras.
- Text/5-Discussion.tex e Text/6-Conclusion.tex: interpretação e conclusões.
- Text/Appendix.tex: álgebra auxiliar e reprodutibilidade.
- Images/: novas figuras. As imagens originais não são incluídas no relatório.
- Bibliography/Sources.bib: as três referências iniciais, disponíveis pelas chaves no arquivo. O main.tex as lista com nocite enquanto o texto não contém citações.

Primeiro desenvolver Darcy isolado; depois transporte térmico e realimentação. Os resultados preparatórios de mixedlaplace não demonstram estabilidade do sistema térmico. A medida para operadores não simétricos ainda deve ser definida e implementada.

## Correção e preservação

A compilação original parava em minted por exigir shell-escape. A inclusão de códigos foi preparada com listings. O idioma e os textos de exemplo foram adaptados; a data antiga e a afiliação fictícia NTNU foram retiradas. Autoria e instituição permanecem a definir.

Backup dos fontes anteriores: modelo_antes_da_adaptacao.tar.gz. O ZIP original na pasta superior também foi preservado.

Modelo de Vebjørn S. Førde (2022), CC BY 4.0: https://creativecommons.org/licenses/by/4.0/. Adaptação para o estudo de Darcy e temperatura; avisos originais preservados em main.tex e Code/NTNU-lab.sty.

## Referência linear de Darcy (5 de dezembro de 2026)

A seção 2 apresenta o modelo, a formulação mista, as normas, as condições de Brezzi,
a construção do problema de autovalores e a distinção entre constante do par e global.
As seções 3 e 4 descrevem o demo e os resultados de cinco malhas; o apêndice indica
as seções e páginas dos livros e da apostila EF2026_notes_RFA.pdf.

Demo: `../monografia/ASCoT_Firedrake/demo/analise_darcy.py`.
Dados de referência: `../monografia/ASCoT_Firedrake/resultados_analise/darcy_wocphzz6/`.
`Images/darcy_constantes.pdf` é uma cópia da figura 03 dessa execução.
Os dados são de Darcy isolado, não do problema térmico. O relatório fornece a base
para posterior síntese no pôster da pasta `monografia/Thermal coupling in numerical stability`;
os arquivos do pôster não foram modificados nesta etapa.
