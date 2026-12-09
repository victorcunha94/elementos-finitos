# Comparativo consistente com darcy.py

Executar `bash run.sh demo/comparacao_pares_darcy.py` no ambiente Firedrake.
O script importa a, b, W, spaces e meshsizes de darcy.py. Portanto usa exatamente
seu quadrado unitário, quatro malhas, famílias e graus, contornos e parâmetros.
Chama somente `test_stability((a,b), W, W_hs)` para o cálculo científico.
Não contém SciPy, SVD, Schur, cálculo próprio de autovalores nem classificação
independente. Taxas e classificação vêm das coleções/resultados do ASCoT.

O arquivo resultados.json preserva parâmetros, valores retornados, taxas,
classificações e indicação de conclusão. É salvo progressivamente. O programa
plotar_comparacao_darcy.py só lê esses dados e gera CSV, figuras e tabela LaTeX.
É possível replotar sem Firedrake, passando a pasta de resultados como argumento.
A montagem Firedrake de J, Mv, D e Mq em N=4 serve somente às figuras; não é
usada para calcular constantes. Os operadores são os mesmos de darcy.py.

A apresentação principal seleciona sete pares do conjunto efetivamente testado;
os gráficos por família e o CSV cobrem todos. CG1/CG1 e RT1/DG1 não pertencem à
lista de graus j<i do darcy.py e não são introduzidos silenciosamente.

Os valores retornados pelo ASCoT não são necessariamente o espectro completo:
number_of_eigenvalues e only_stable permanecem nos padrões do demo. Logo
zeros_detectados não deve ser interpretado como dimensão total do núcleo.
Quando beta é singular, o ASCoT omite alpha; isso permanece ausente, não zero.
A rotina não fornece autovetores: este comparativo não produz modos de pressão.

Os experimentos anteriores no retângulo físico são históricos distintos.
Não se deve misturar seus números ou figuras com os do quadrado unitário.

Validação concluída em darcy_ascot_4srxgxm6: 48 famílias, 192 combinações
par/malha, 11 famílias aprovadas. As 48 decisões coincidem com darcy.py, e
as constantes coincidem com sua saída arredondada (rtol=5e-5, atol=1e-10).
Gerados 8 gráficos de constantes (seleção e três famílias, beta e alpha),
192 figuras individuais de matrizes, CSV e tabelas LaTeX, além do JSON.

Todos os oito gráficos de constantes usam escala log--log, mantendo h
decrescente para a direita. Os valores atuais são positivos. Se houver zeros
em outra execução, a plotagem emite erro explícito, sem inventar valores positivos.
