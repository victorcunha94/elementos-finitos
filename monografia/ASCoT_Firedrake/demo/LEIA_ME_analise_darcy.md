# Análise de Darcy linear

No ambiente firedrake, a partir de ASCoT_Firedrake:

```bash
bash run.sh demo/analise_darcy.py
```

O arquivo é baseado em analise_mixedlaplace.py e no bloco Darcy de
`Artigo_TH/TH_SFI/manufat_dg0_roy_sfi/backup/dg0_sfi_manufat_mms2.py`.
Não importa nem executa esse programa FEniCSx. Usa RT1/DG0 (RT0 clássico),
Lx=670.56, Ly=365.76, mu=K=rho=1, u=(1,0) imposto em componente normal
na esquerda, topo e fundo; p=0 naturalmente na direita.
A temperatura não participa. As malhas são deliberadamente pequenas:
2, 4, 6, 8, 10 subdivisões por direção, trianguladas com diagonal right.
Logo, não reproduz as malhas 55x15 a 440x120 do estudo de origem.

## O que é calculado

- H: resistência física (mu/K)*(u,v).
- D: acoplamento (div(u),q).
- Mv: produto interno H(div), incluindo div(u)*div(v).
- Mq: produto interno L2 da pressão.
- J=[[H,-D.T],[-D,0]]: matriz física de Darcy.
- beta: raiz do menor autovalor de D solve(Mv,D.T) p = lambda Mq p.
- gamma: menor módulo dos autovalores de J z = theta M z, com M=diag(Mv,Mq).
  Esta igualdade depende da simetria de J e é conferida por SVD ponderada.
- alpha: coercividade de H sobre ker(D), igual a mu/K=1 neste par.

Os graus de liberdade de fluxo normal prescrito são eliminados antes dos
cálculos espectrais. Não se impõe pressão de média zero, pois há pressão
prescrita na saída. Mudar esses contornos muda os espaços e o teste.
Os sinais negativos dos autovalores globais são próprios do ponto de sela.

O limiar para lambda=beta² é 1e-12; o valor padrão 1e-5 do ASCoT apagaria
o menor autovalor físico neste domínio (aproximadamente 5.49e-6).
A chamada ASCoT usa LAPACK e esse limiar somente durante a comparação,
restaurando os parâmetros ao final. O núcleo do ASCoT não foi alterado.
O ASCoT mantém modos artificiais de contorno lambda=1; a comparação é
somente do mínimo, que aqui é menor que 1, não das multiplicidades.

## Saídas

Cada execução cria resultados_analise/darcy_<identificador>/, sem sobrescrever
execuções anteriores. Quatro figuras, em PNG e PDF vetorial:

1. 01_matrizes: estrutura do operador e dos blocos.
2. 02_espectro: espectro do par e espectro global com sinais, em escala symlog.
3. 03_constantes: beta, gamma e alpha em função de h.
4. 04_modos_pressao: os dois primeiros autovetores L2-normalizados em N=4.
   São modos espectrais, não soluções físicas; seus sinais são arbitrários.

CSV contém espectros, constantes e erros. NPZ contém matrizes e modos em N=4,
na ordem velocidade livre seguida de pressão.

## Verificações incorporadas

O programa interrompe com erro se falhar a comparação com a SVD ponderada,
QZ, resíduos, ASCoT, coercividade no núcleo ou a solução conhecida.
A solução física deve satisfazer u=(1,0), p_h=projeção DG0 de Lx-x,
div(u)=0 e fluxos [-Ly,Ly,0,0]. O erro RMS de pressão em relação à função
exata é Lx/(N*sqrt(18)), de ordem um, e não zero.
Executar apenas em um processo; álgebra densa não é adequada às malhas
originais grandes. O teste não demonstra estabilidade do sistema térmico.

A teoria e os resultados de referência foram escritos no relatório
NTNU_Laboratory_Report_in_Physics, com indicações de seções e páginas das fontes.

## Mapas da solução de pressão (band-plots)

Além das quatro figuras espectrais, são geradas em N=4 e N=10:

- 05_pressao_faixas_N*: pressão exata, pressão calculada em DG0 e erro pontual.
- 06_pressao_bandas_pb_N*: pressão exata e calculada em oito faixas alternadas
  pretas e brancas, inspiradas na apresentação das Figuras 11–13 de Chapelle–Bathe.

Todas incluem a malha. Os mesmos intervalos de pressão são usados nos dois
campos e nas duas malhas. DG0 é desenhado sem suavização; o erro usa DG1,
que representa exatamente a diferença entre a constante por célula e a pressão
afim. Seus extremos são calculados nos vértices locais, não pelos valores dos
DOFs internos de DG1. A escala do erro varia com a malha e está indicada.
Os padrões serrilhados do erro e os saltos da aproximação DG0 não demonstram,
por si só, instabilidade. Neste caso a solução é verificada e o par é estável
nas malhas examinadas; não é uma reprodução do problema elástico do artigo.

pressao_N*.npz guarda coordenadas, triângulos, pressão por célula e níveis.
Essas figuras mostram a solução física, enquanto 04_modos_pressao mostra
os autovetores. Resultados finais desta extensão: darcy_2yfvug4k.

## Origem das constantes

As constantes publicadas agora vêm das rotinas ASCoT:
`compute_brezzi_infsup`, `compute_brezzi_coercivity` e
`compute_babuska_infsup`. Inicialmente apenas beta era confrontada com ASCoT,
enquanto a extração principal era feita diretamente por álgebra densa.
Os cálculos densos permanecem como verificações independentes e fornecem
as matrizes e modos das figuras, sem substituir as constantes do ASCoT.
A execução darcy_q308p7ki passou nas cinco malhas após essa correção.
