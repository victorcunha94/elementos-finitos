# Exercício computacional 6 — Poisson

## Problema e metodologia

Resolveu-se -div(mu grad u)=f em [0,1]^2, com u=ue na fronteira,
ue=sin(2*pi*x) sin(2*pi*y), mu=1+cos(2*pi*x) cos(2*pi*y)
e f=-div(mu grad ue), obtido por diferenciação simbólica UFL.
A integral exata de ue é zero.

Refinamentos: [16, 32, 64, 128, 256]. Graus: [1, 2]. Células: ['triangles', 'quads'].
Usou-se CG (P_k em triângulos, Q_k em quadriláteros) e solução por LU.
Quadratura: max(10, 2*k+6).
Os erros são integrados contra a expressão exata. EH1 inclui o termo L2.
Taxa = log(E_anterior/E_atual)/log(h_anterior/h_atual).

## Resultados

| Células | k | N | h | EL2 | taxa L2 | EH1 | taxa H1 | EInt | taxa integral |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| triangles | 1 | 16 | 6.2500e-02 | 2.104010e-02 | -- | 8.666358e-01 | -- | 2.979352e-04 | -- |
| triangles | 1 | 32 | 3.1250e-02 | 5.330830e-03 | 1.981 | 4.357076e-01 | 0.992 | 5.095181e-05 | 2.548 |
| triangles | 1 | 64 | 1.5625e-02 | 1.337056e-03 | 1.995 | 2.180812e-01 | 0.998 | 6.877941e-06 | 2.889 |
| triangles | 1 | 128 | 7.8125e-03 | 3.345930e-04 | 1.999 | 1.090529e-01 | 1.000 | 1.047478e-06 | 2.715 |
| triangles | 1 | 256 | 3.9062e-03 | 8.367712e-05 | 2.000 | 5.452485e-02 | 1.000 | 1.995364e-07 | 2.392 |
| triangles | 2 | 16 | 6.2500e-02 | 5.662205e-04 | -- | 6.749755e-02 | -- | 1.160790e-04 | -- |
| triangles | 2 | 32 | 3.1250e-02 | 6.930220e-05 | 3.030 | 1.688849e-02 | 1.999 | 7.176130e-06 | 4.016 |
| triangles | 2 | 64 | 1.5625e-02 | 8.618120e-06 | 3.007 | 4.222299e-03 | 2.000 | 4.447802e-07 | 4.012 |
| triangles | 2 | 128 | 7.8125e-03 | 1.075898e-06 | 3.002 | 1.055573e-03 | 2.000 | 2.770239e-08 | 4.005 |
| triangles | 2 | 256 | 3.9062e-03 | 1.344449e-07 | 3.000 | 2.638929e-04 | 2.000 | 1.729293e-09 | 4.002 |
| quads | 1 | 16 | 6.2500e-02 | 7.247419e-03 | -- | 5.036646e-01 | -- | 4.044616e-16 | -- |
| quads | 1 | 32 | 3.1250e-02 | 1.811345e-03 | 2.000 | 2.518356e-01 | 1.000 | 5.270849e-16 | -- |
| quads | 1 | 64 | 1.5625e-02 | 4.528217e-04 | 2.000 | 1.259152e-01 | 1.000 | 1.068482e-15 | -- |
| quads | 1 | 128 | 7.8125e-03 | 1.132047e-04 | 2.000 | 6.295717e-02 | 1.000 | 2.901990e-15 | -- |
| quads | 1 | 256 | 3.9062e-03 | 2.830114e-05 | 2.000 | 3.147853e-02 | 1.000 | 2.389129e-15 | -- |
| quads | 2 | 16 | 6.2500e-02 | 2.457185e-04 | -- | 2.555743e-02 | -- | 1.936927e-16 | -- |
| quads | 2 | 32 | 3.1250e-02 | 3.076372e-05 | 2.998 | 6.385095e-03 | 2.001 | 7.422126e-16 | -- |
| quads | 2 | 64 | 1.5625e-02 | 3.847084e-06 | 2.999 | 1.595977e-03 | 2.000 | 1.372749e-15 | -- |
| quads | 2 | 128 | 7.8125e-03 | 4.809370e-07 | 3.000 | 3.989749e-04 | 2.000 | 5.962660e-16 | -- |
| quads | 2 | 256 | 3.9062e-03 | 6.011875e-08 | 3.000 | 9.974249e-05 | 2.000 | 3.489189e-14 | -- |

## Observações sobre os resultados

- quads, k=1: redução em todos os refinamentos: L2=sim, H1=sim. Últimas taxas: L2=2.000, H1=1.000.
- quads, k=2: redução em todos os refinamentos: L2=sim, H1=sim. Últimas taxas: L2=3.000, H1=2.000.
- triangles, k=1: redução em todos os refinamentos: L2=sim, H1=sim. Últimas taxas: L2=2.000, H1=1.000.
- triangles, k=2: redução em todos os refinamentos: L2=sim, H1=sim. Últimas taxas: L2=3.000, H1=2.000.

Sob as hipóteses clássicas de regularidade e elipticidade uniforme,
as referências são O(h^(k+1)) em L2 e O(h^k) em H1.
Neste enunciado, mu se aproxima de zero junto a pontos da fronteira.
Portanto, essas estimativas não devem ser aplicadas automaticamente;
as taxas acima são experimentais.

O erro da integral não é uma norma: contribuições de sinais opostos
podem se cancelar. A simetria pode produzir valores próximos da
precisão numérica mesmo quando EL2 e EH1 são maiores.
Taxas da integral envolvendo erros <= 1.0e-12
foram omitidas (--). O limiar é indicativo, não uma estimativa rigorosa
do arredondamento. Taxas acima dele também exigem interpretação.

h=1/N segue o enunciado; o diâmetro dos triângulos é sqrt(2)/N.
O fator constante não altera as taxas. A comparação entre células
a N fixo não iguala o número de elementos ou graus de liberdade.
Antes de concluir sobre taxas inesperadas, repetir os casos
relevantes com quadratura maior e comparar os erros.

## Gráficos

![Erro L2](convergencia_EL2.png)

![Erro H1](convergencia_EH1.png)

![Erro da integral](convergencia_EInt.png)

Fonte: apostila da disciplina, seção 6.10, páginas 67–69.
