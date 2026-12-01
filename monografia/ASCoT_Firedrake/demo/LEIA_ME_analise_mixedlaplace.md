# Análise visual de mixedlaplace.py

Execute na raiz de ASCoT_Firedrake:

```bash
conda activate firedrake
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
python demo/analise_mixedlaplace.py
```

Cada execução cria uma pasta nova em `resultados_analise/mixedlaplace_*`.
O demo é serial e usa álgebra densa nas malhas pequenas N=2,4,6,8,10.
Não amplie indiscriminadamente: a memória cresce quadraticamente e o custo
da decomposição densa cresce aproximadamente de forma cúbica no número de incógnitas.

## O que foi preservado

Mesma malha triangular com diagonal right, mesmos produtos internos H(div)/L2,
mesmo acoplamento b(v,q)=integral(div(v)q) e mesma tolerância eps do ASCoT.
O caso CG1 vetorial/CG1 é o do demo original. Acrescenta-se RT1/DG0 para comparação.
Não há condições essenciais de velocidade ou imposição de média zero na pressão,
assim como no demo original. Não se impõem as condições do experimento térmico.
O teste estudado é o de **inf-sup de Brezzi**, não o de coercividade.

## Como são obtidos os autovalores

O lápis misto é A z=lambda B z, com

```
A = [ Mv   D^T ]       B = [ 0    0  ]
    [ D     0  ]           [ 0   -Mq ]
```

Mv representa integral(u.v + div(u)div(v)), Mq representa integral(pq) e
D representa integral(q div(u)). Os índices são extraídos dos campos PETSc
e as matrizes são reordenadas em velocidade primeiro, pressão depois.

A primeira equação dá u=-Mv^{-1}D^T p. Substituindo na segunda, obtém-se

```
S p = lambda Mq p,    S = D Mv^{-1} D^T.
```

O script calcula a ação Mv^{-1}D^T por solução linear, não por inversão explícita.
O problema reduzido simétrico fornece todos os autovalores finitos e seus modos
de pressão. B é singular: NÃO calculamos B^{-1}A. O lápis misto também possui
autovalores infinitos associados ao bloco sem massa em B; eles são contados,
mas não entram nas constantes.

Em cada uma das dez combinações par/malha, o código verifica:

1. Concordância de todos os autovalores finitos com QZ/LAPACK no lápis A,B original.
2. Concordância da constante, constante reduzida e número de zeros com ASCoT/SLEPc.
3. Resíduo relativo dos autovetores reconstruídos no lápis misto menor que 1e-10.

O limiar original eps=1e-5 é aplicado a **lambda**, antes da raiz quadrada.
Números negativos da ordem do arredondamento são classificados como zero.
Negatividade abaixo de -1e-10 interrompe a análise. A quantidade de zeros é
um diagnóstico dependente da tolerância e deve ser declarada no estudo.

## As quatro figuras

### 01_matrizes.png — onde estão os acoplamentos?

Padrões de esparsidade de A e B em N=4 para os dois pares. Os traços vermelhos
separam velocidade e pressão. Uma marca indica entrada de módulo maior que
1e-12, para remover ruído de arredondamento. O limiar vale para esta escala
adimensional. Mudar a base ou reordenar os graus de liberdade pode mudar a
aparência sem mudar o problema matemático.

Observe o bloco de pressão nulo de A e o bloco de velocidade nulo de B.
As matrizes pertencem ao TESTE de estabilidade; Mv inclui a norma H(div),
não apenas o termo de resistência de uma simulação de Darcy.

### 02_espectro.png — quais modos são pouco controlados?

Todos os autovalores finitos em N=4, ordenados. O título informa o número de
zeros detectados e o número de infinitos omitidos. Os dois painéis têm o
mesmo significado, mas quantidades de modos diferentes porque os espaços
possuem dimensões diferentes. Não compare “o modo de índice 5” entre os pares
como se representasse a mesma perturbação física.

### 03_constantes.png — o que acontece ao refinar?

Esquerda: beta do espaço completo. Se houver qualquer modo nulo, beta=0.
Direita: beta reduzida, raiz do menor lambda positivo após excluir zeros.
O eixo h decresce para a direita: caminhar à direita significa refinar.

Uma constante reduzida positiva NÃO torna estável um espaço que possui modos
nulos. O gráfico do espaço completo usa eixo vertical linear para não ocultar
beta=0. O gráfico reduzido usa escala log-log.

Os resultados são evidência numérica nas malhas testadas, não demonstração de
limite positivo uniforme para todas as malhas. O segundo par deve ser avaliado
nas normas e nos contornos aqui especificados, não transferido automaticamente
para qualquer problema de Darcy ou Stokes.

### 04_modos_pressao.png — como é uma pressão que o acoplamento não controla?

Em N=4 são exibidos todos os modos classificados como nulos do CG1/CG1 e o
menor modo positivo do RT1/DG0. Todos têm norma L2 igual a 1 e usam uma escala
de cores comum. São **perturbações espectrais**, não soluções físicas de pressão.

O sinal de um autovetor é arbitrário. Quando o núcleo possui dimensão maior
que 1, o solver pode devolver outra base do mesmo núcleo: padrões individuais
podem mudar entre máquinas/versões. O subespaço nulo é o objeto relevante.
Não se removeu a pressão constante: neste problema ela não deve ser descartada
por uma regra copiada de outra escolha de condições de contorno.

## Dados para estudar ou fazer outros gráficos

- `resumo.csv`: graus de liberdade, hmax, zeros, infinitos, menor lambda positivo,
  beta, beta reduzida e resíduo relativo máximo dos modos.
- `autovalores.csv`: todos os autovalores finitos, por par e malha.
- `matrizes_CG1-CG1_N4.npz` e `matrizes_RT1-DG0_N4.npz`: A, B, Mv, D, Mq, S,
  autovalores e coeficientes dos modos de pressão. Podem ser lidos com np.load.

Os coeficientes dos modos estão na base Firedrake da malha N=4; os arquivos
NPZ isolados não são um formato de checkpoint completo da malha/elemento.

## Roteiro de estudo

1. Leia o demo original e localize o termo div(v)*q e os produtos internos.
2. Veja como esses mesmos termos geram os três blocos Mv, D e Mq.
3. Faça no papel a eliminação de u e confira o sinal positivo de S.
4. Compare número de zeros e beta: não comece apenas pela constante reduzida.
5. Compare as figuras dos modos com a expressão D^T p=0 para um modo nulo.
6. Leia o refinamento e discuta o que os dados permitem e não permitem concluir.

Este demo adiciona visualização e verificações; não altera o algoritmo do ASCoT
nem o demo original. A suíte histórica de regressão mantém seus sete demos de
referência; este demo gráfico é executado separadamente, pois cria diretórios
novos e seu texto de saída não é uma referência numérica histórica.

## Caderno de álgebra

Para refazer as contas à mão, leia [Do problema misto aos autovalores](../docs/DO_PROBLEMA_MISTO_AOS_AUTOVALORES.md). Inclui derivação da condição inf-sup, montagem dos blocos, exemplos resolvidos e exercícios com respostas.
