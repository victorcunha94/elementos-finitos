# Validação do demo de Darcy — 5 de dezembro de 2026

Execução serial no Conda firedrake. Comandos executados:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bash run.sh demo/analise_darcy.py
bash run.sh test/test_numerics.py
```

Resultado: cinco malhas aprovadas no demo e 8/8 testes numéricos existentes aprovados.
Dados desta execução: `resultados_analise/darcy_wocphzz6/`, incluindo logs e CSV.

- Nenhum modo nulo de pressão nas cinco malhas.
- beta de 0.0023430890567244 a 0.0023425501728195.
- gamma de 5.4900663277427e-6 a 5.4875413121875e-6.
- alpha=1 até arredondamento.
- Resíduo relativo do lápis auxiliar menor que 5e-16.
- Concordância entre autovalores reduzidos, SVD ponderada, QZ e ASCoT.
- Solução física validada: velocidade constante, pressão igual à projeção DG0,
  divergência nula, fluxos de entrada/saída e erro RMS de pressão Lx/(N sqrt(18)).

Revisão visual das quatro figuras, exportadas em PNG e PDF. O espectro global
usa escala symlog para tornar visíveis autovalores negativos pequenos.
Ajuste de margem desse gráfico feito a partir do NPZ validado, sem alterar dados.
O relatório foi compilado por latexmk/Biber e revisado visualmente.

O demo original, o núcleo do ASCoT e o programa FEniCSx de origem não foram alterados.
O executor test/test.py apenas exclui o novo demo gráfico da comparação com logs
históricos, assim como já fazia com analise_mixedlaplace.py; ele possui verificações
próprias. A suíte completa de demos históricos não foi executada nesta tarefa.
Não foram estudados temperatura, viscosidade variável ou execução MPI paralela.

## Extensão de figuras de pressão

Executado novamente em cinco malhas com as verificações originais aprovadas.
Conferidos também erro RMS do campo DG1 e seus extremos nos vértices.
Saída: resultados_analise/darcy_2yfvug4k. As constantes e erros coincidem com a
referência anterior; a forma variacional e o teste espectral não foram alterados.
Novas figuras PNG e PDFs revisados visualmente. A suíte de oito testes não foi
repetida para esta extensão de visualização.
