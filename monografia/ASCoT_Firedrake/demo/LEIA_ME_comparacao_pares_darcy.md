# Comparação de pares de Darcy

Executar na raiz de ASCoT_Firedrake:

```bash
conda activate firedrake
bash run.sh demo/comparacao_pares_darcy.py
```

O demo preserva `analise_darcy.py` e gera uma nova pasta `resultados_analise/pares_darcy_*`.
Usa matrizes densas, em serial, para manter a álgebra visível. Não resolve temperatura.

## O que é comparado

Sete pares, nas malhas triangulares N=2,4,6,8,10, com diagonal right e domínio
670.56 x 365.76. Graus na convenção Firedrake: RT1 é o RT0 clássico.
O problema físico de referência é Darcy linear com propriedades unitárias.
A constante de Brezzi aqui depende de b(v,q)=(div(v),q) e das normas, não da
viscosidade/permeabilidade no bloco de massa da velocidade.

As perturbações da velocidade têm componente normal nula à esquerda, no fundo
e no topo; à direita há pressão natural. Não se remove a média da pressão:
a saída fixa seu nível. Para CG, somente ux é restringida à esquerda e somente
uy no fundo/topo. Restringir o vetor inteiro introduziria outra condição.

Todos usam H(div) para velocidade e L2 para pressão:

    Mv[i,j] = (phi_j,phi_i) + (div(phi_j),div(phi_i))
    Mq[i,j] = (psi_j,psi_i)
    D[i,j]  = (div(phi_j),psi_i)
    S       = D Mv^{-1} D^T
    S q     = lambda Mq q
    beta_h  = sqrt(lambda_min), incluindo os zeros

Na implementação, resolve-se Mv X = D^T, sem formar a inversa.
Se houver núcleo de pressão, beta_h=0; beta_h+ usa somente o menor autovalor
positivo e é um diagnóstico do espaço reduzido, não a constante do par completo.
O corte em lambda é 1e-12. A contagem é confrontada com rank por SVD usando
uma tolerância relativa independente, para não confundir modo físico pequeno e zero.

## Figuras e dados

- `01_comparacao_inf_sup.png/.pdf`: gráfico principal, uma curva por par.
  Eixo horizontal logarítmico, h diminuindo para a direita; eixo vertical linear
  para mostrar zeros sem substituir por valores artificiais. Curvas próximas
  realmente se sobrepõem; não foram deslocadas para separá-las.
- `02_comparacao_reduzida.png/.pdf`: diagnóstico beta_h+, excluindo o núcleo.
  Não usar isoladamente para afirmar estabilidade.
- `resumo.csv`: constantes, dimensão do núcleo, dimensões e resíduos.
- `espectro_*.npz`: autovalores e valores singulares para cada teste.

A organização comparativa é inspirada na Figura 2 de Inf-Sup Testing of Upwind
Methods. Não se reproduzem seu problema de transporte, Pe=100 nem sua norma H1
modificada. Aqui também invertemos a orientação horizontal para mostrar refinamento
para a direita. Nenhum parâmetro térmico foi introduzido.

## Resultado executado

Execução: `resultados_analise/pares_darcy_3uy6z3gq`, 35 casos aprovados.

| Par | beta, N=2 | beta, N=10 | Núcleo de pressão, N=10 |
|---|---:|---:|---:|
| RT1–DG0 | 0.0023430891 | 0.0023425502 | 0 |
| RT2–DG1 | 0.0023426997 | 0.0023425081 | 0 |
| BDM1–DG0 | 0.0023825179 | 0.0023441132 | 0 |
| Taylor–Hood CG2–CG1 | 0.0023507754 | 0.0023425789 | 0 |
| CG1–CG1 | 0 | 0 | 2 |
| CG1–DG0 | 0.0017895018 | 0.00037487954 | 0 |
| RT1–DG1 | 0 | 0 | 400 |

RT, BDM e Taylor–Hood apresentam constantes praticamente constantes neste intervalo.
CG1–DG0 tem queda aproximadamente proporcional a h nas malhas mais finas, embora
não tenha núcleo exato nessas malhas. CG1–CG1 tem dois modos nulos em cada malha.
RT1–DG1 tem 4N² modos nulos: há dois modos locais de DG1 por triângulo que são
invisíveis à divergência de RT1, que é constante por célula.

Essas são evidências para estas malhas e condições, não uma prova assintótica.
A estabilidade completa de Darcy exige também coercividade de a(u,v) no núcleo
de D. Em particular, para Taylor–Hood div(CG2) não está contido em CG1: ser estável
no teste de pressão não autoriza concluir estabilidade completa em H(div).
Este demo não calcula alpha_h nem a constante global gamma_h. Esses testes são
um próximo passo distinto. Os valores absolutos dependem do domínio e da norma;
não devem ser comparados diretamente com os do problema unitário de mixedlaplace.

## Verificações realmente executadas

Para cada caso: Cholesky das normas, concordância de todos os autovalores com
os quadrados dos valores singulares ponderados, contagem independente do núcleo,
resíduo generalizado abaixo de 1e-10 e integral do traço normal das bases livres
nula nos lados prescritos. RT1–DG1 também é confrontado com a dimensão exata
4N² do núcleo; os pares RT/DG e BDM/DG compatíveis não têm núcleo nesta execução.
As constantes de RT1–DG0 reproduzem o demo original. Os gráficos PNG foram
inspecionados visualmente. Não se executou novamente toda a suíte histórica:
o núcleo ASCoT e as referências não foram alterados.

## Matrizes individuais

A execução `pares_darcy_c8raxlw5` reproduziu os 35 resultados anteriores. Para N=4,
salva J, H, Mv, D e Mq em sete NPZ. São geradas 28 figuras individuais
(PNG e PDF) em `matrizes_individuais/`, uma por par e matriz J, Mv, D, Mq.
Para replotar os arquivos sem remontar o problema:

```bash
python demo/plotar_matrizes_pares.py resultados_analise/pares_darcy_c8raxlw5
```

Pontos representam entradas com módulo >1e-12, não magnitude ou posto.
O relatório inclui as figuras separadas, com duas figuras independentes por página.

## Correção do uso do ASCoT

A implementação inicial calculava diretamente beta com SciPy. Isso não atendia
ao requisito de usar o ASCoT como núcleo do estudo. O demo agora chama
`compute_brezzi_infsup` com `create_inner_products(["Hdiv", "L2"])`.
Beta, beta reduzida e contagem do núcleo vêm do objeto `InfSupConstant`.
A álgebra SciPy é somente verificação independente e extração de modos/figuras.
Os CSV identificam a origem na coluna `metodo`.

Solicita-se explicitamente `number_of_eigenvalues = W.dim()` e solver LAPACK
para obter o espectro completo, inclusive zeros. O limiar eps=1e-12 é mantido.
Os parâmetros anteriores são restaurados após cada chamada. A solicitação
explícita evita uma segunda resolução redundante no backend ao encontrar zeros;
a primeira execução com solicitação padrão de um autovalor sofreu SEGV do PETSc.
Não foi alterado o núcleo do pacote ASCoT.

Validação concluída: `pares_darcy_7queexog`, 35 casos aprovados.
As constantes e as contagens de núcleo reproduzem a execução anterior
(rtol=1e-7, atol=1e-10 para constantes; contagens inteiras idênticas).
