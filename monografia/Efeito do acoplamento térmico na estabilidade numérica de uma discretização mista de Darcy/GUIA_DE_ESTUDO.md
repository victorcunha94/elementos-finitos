# Efeito do acoplamento térmico na estabilidade numérica de uma discretização mista de Darcy

**Plano de trabalho e guia de estudo — versão inicial**

Este documento organiza um estudo numérico pequeno, voltado a um pôster, e explica o primeiro experimento implementado. O objetivo é entender e verificar cada etapa antes de acrescentar complexidade. Resultados esperados são hipóteses; somente resultados efetivamente medidos devem ser apresentados como conclusões.

## 1. Introdução: qual problema estamos estudando?

Um fluido atravessa um meio poroso por causa de uma diferença de pressão. A lei de Darcy relaciona a velocidade à pressão e à resistência oferecida pelo meio. Se o fluido entra mais quente que o meio, ele transporta energia; a condução também espalha calor.

No modelo completo que motivou este trabalho, a permeabilidade é heterogênea e as propriedades dependem da temperatura e da pressão. Essa riqueza física dificulta separar a origem de problemas numéricos. Começaremos, portanto, com um meio homogêneo, propriedades constantes e uma geometria simples.

A discretização terá três campos físicos: velocidade, pressão e temperatura. Usaremos uma velocidade conforme em H(div) e pressão/temperatura constantes por célula. A continuidade da componente normal da velocidade favorece a descrição de fluxos conservativos entre células.

O ASCoT original investiga constantes de estabilidade de discretizações variacionais. Nossa extensão futura estudará o Jacobiano de Darcy–temperatura com normas definidas e valores singulares, pois o transporte produz um operador geralmente não simétrico. **O primeiro demo deste projeto ainda não calcula constantes inf-sup:** ele estabelece a referência física e numérica que será analisada depois.

### Objetivo geral

Investigar numericamente como o acoplamento entre Darcy e transporte térmico influencia a constante inf-sup discreta de um operador linearizado e seus modos menos controlados.

### Objetivos específicos

1. Construir uma referência linear verificável com propriedades constantes.
2. Verificar solução de Darcy, conservação térmica e implementação dos fluxos.
3. Construir e verificar o Jacobiano do sistema de três campos.
4. Comparar o operador acoplado com uma referência algébrica sem os blocos de acoplamento.
5. Se houver tempo, incluir uma única dependência não linear: viscosidade em função da temperatura.

## 2. Perguntas que queremos responder

| Pergunta | Como responder | Situação |
|---|---|---|
| Darcy reproduz uma solução conhecida? | Comparar u e p com solução exata e média celular | Implementado |
| O transporte conserva energia e usa corretamente os fluxos? | Balanço global a cada passo e referência independente 1D | Implementado |
| O resultado muda de modo consistente ao refinar malha e tempo? | Refinar h e dt separadamente; comparar perfis e erros | Estudo posterior |
| O acoplamento modifica a constante inf-sup normalizada? | Comparar Jacobianos com e sem bloco de acoplamento | Não implementado |
| Quais campos dominam os modos menos controlados? | Visualizar vetores singulares nas normas escolhidas | Não implementado |
| Viscosidade dependente de T modifica esses indicadores? | Pequena varredura em um parâmetro de não linearidade | Opcional |

Não queremos demonstrar, nesta primeira etapa, estabilidade de qualquer trio de elementos em qualquer regime. Não vamos interpretar convergência do solver como prova de estabilidade da discretização.

## 3. Hipóteses e simplificações

- Meio saturado, homogêneo e isotrópico; K constante.
- Fluido incompressível; densidade constante.
- Darcy sem inércia e sem gravidade.
- Equilíbrio térmico local: uma temperatura para fluido e sólido.
- Capacidade térmica efetiva e condutividade constantes.
- Sem fontes internas de massa ou calor.
- Problema bidimensional no quadrado unitário.
- Execução serial; solvers diretos para evitar que escolhas de precondicionador confundam a análise inicial.

A malha será de **quadrados ortogonais**. Essa escolha permite difusão de dois pontos sem o gradiente reconstruído QR do modelo SPE10. O monolítico SPE10 usa também o campo auxiliar G; aqui não há essa quarta incógnita.

## 4. Equações governantes

### 4.1 Modelo dimensional que dá origem ao caso simples

Se u é a velocidade de Darcy, p a pressão e T a temperatura:

\[
\frac{\mu}{K}u+\nabla p=0,\qquad \nabla\cdot u=0,
\]

\[
C\,\partial_t T+\rho_f c_f\,\nabla\cdot(uT)
-\nabla\cdot(k_{\mathrm{eff}}\nabla T)=0.
\]

Aqui \(C=\phi\rho_f c_f+(1-\phi)\rho_s c_s\) é a capacidade térmica volumétrica efetiva. A porosidade já aparece em C; u é a velocidade de Darcy, não a velocidade intersticial. Todos esses coeficientes são constantes no primeiro caso.

### 4.2 Forma adimensional implementada

Tomando comprimento L, diferença de pressão P e diferença de temperatura \(\Delta T\), podemos escolher \(U=KP/(\mu L)\) e escala de tempo \(t_c=CL/(\rho_f c_f U)\). Escrevendo a temperatura normalizada como \((T-T_{\mathrm{frio}})/\Delta T\), as equações ficam, omitindo os asteriscos:

\[
u+\nabla p=0,\qquad \nabla\cdot u=0,
\]

\[
\partial_t T+\nabla\cdot(uT)-\kappa\Delta T=0,
\qquad \kappa=\frac{k_{\mathrm{eff}}}{\rho_f c_f UL}.
\]

No demo, \(\kappa=0{,}01\). O Péclet baseado no domínio é \(Pe=1/\kappa=100\), pois a solução de referência tem velocidade unitária. O Péclet de célula \(Pe_h=h/\kappa\) varia com a malha. Temperaturas 0 e 1 são valores normalizados, não kelvin.

### 4.3 Domínio e condições de contorno

\(\Omega=(0,1)^2\). As fronteiras são esquerda \(\Gamma_L\), direita \(\Gamma_R\), inferior \(\Gamma_B\) e superior \(\Gamma_T\).

| Campo | Esquerda | Direita | Inferior e superior |
|---|---|---|---|
| Darcy | p=1 | p=0 | u·n=0 |
| Temperatura | T=1 | fluxo difusivo normal zero; advecção para fora | fluxo difusivo normal zero; u·n=0 |

Inicialmente \(T(x,y,0)=0\) no interior. A entrada muda para 1 a partir do início do experimento. Há incompatibilidade pontual entre dado inicial e contorno em t=0; isso gera a frente térmica e recomenda cuidado ao interpretar taxas de convergência próximas desse instante.

A pressão prescrita nos lados fixa seu nível: **não precisamos impor média zero**.

### 4.4 Solução conhecida de Darcy

\[
p(x,y)=1-x,\qquad u(x,y)=(1,0).
\]

A velocidade está no espaço discreto. A pressão linear não está em DG0; o valor discreto esperado é sua média em cada célula. Para quadrados de lado h:

\[
\|p-p_h\|_{L^2(\Omega)}=\frac{h}{\sqrt{12}}.
\]

Essa identidade dá uma verificação quantitativa: o erro não deve ser zero, mas deve diminuir pela metade quando h diminui pela metade.

## 5. Discretização e ligação com o código

### 5.1 Espaços

No Firedrake:

```python
mesh = UnitSquareMesh(N, N, quadrilateral=True)
V = FunctionSpace(mesh, "RTCF", 1)
Q = FunctionSpace(mesh, "DQ", 0)
W = V * Q
```

RTCF1 é a família Raviart–Thomas conforme em H(div), de menor ordem, em quadriláteros. DQ0 é constante por célula: cumpre aqui o papel de DG0. A designação de grau da API não deve ser confundida com todas as convenções usadas nos livros.

O par misto W é usado em Darcy. A temperatura é resolvida em Q, depois de calcular u. Portanto, ainda não se monta um espaço monolítico de três campos.

### 5.2 Forma fraca de Darcy

Multiplicando por testes v e q e integrando a pressão por partes:

\[
(u,v)-(p,\nabla\cdot v)-(q,\nabla\cdot u)
=-\langle p_D,v\cdot n\rangle_{\Gamma_L\cup\Gamma_R}.
\]

O sinal negativo na equação de conservação é uma convenção que deixa a matriz simétrica indefinida e não altera a equação \(\nabla\cdot u=0\). Os testes v têm fluxo normal zero nas paredes superior e inferior. As pressões dos lados aparecem naturalmente no lado direito; a condição essencial é a do fluxo normal nas paredes.

Essa estrutura segue a formulação mista dos exemplos ASCoT, especialmente o acoplamento divergência–pressão, e os exemplos mistos do Firedrake. Não é uma cópia literal do demo espectral: aqui resolvemos um problema com dados de contorno.

### 5.3 Transporte térmico: balanço em cada célula

Se K é uma célula, com área \(|K|\), a equação discreta é:

\[
|K|\frac{T_K^{n+1}-T_K^n}{\Delta t}
+\sum_{e\subset\partial K}|e|
\left(F_{a,K,e}^{n+1}+F_{d,K,e}^{n+1}\right)=0.
\]

Os fluxos são positivos para fora da célula. Com temperatura constante em cada célula, as integrais de volume envolvendo seu gradiente não fornecem o transporte/difusão: a informação passa pelas faces.

**Advecção upwind.** Se \(a=u_h\cdot n_K\), usamos \(F_a=aT_{\mathrm{up}}\). A temperatura a montante é a da célula K se a>0 e a da célula vizinha se a<0. Na entrada, usa-se T=1; na saída, a temperatura interna. Em UFL:

\[
a^+=\tfrac12(a+|a|),\quad a^-=\tfrac12(a-|a|),\quad
\widehat{uT}\cdot n^+=a^+T^++a^-T^-.
\]

**Difusão de dois pontos.** Numa face entre K e L:

\[
F_{d,K,e}=\kappa\frac{T_K-T_L}{d_{KL}}.
\]

Nesta malha, \(d_{KL}=h\). Na entrada, a distância do centro à parede é h/2, logo \(F_d=(2\kappa/h)(T_K-1)\). Nas demais paredes o fluxo difusivo é zero. O sinal é consistente com o fluxo físico \(-\kappa\nabla T\).

As integrais de faces implementam, portanto,

\[
\sum_{e\in\mathcal E_i}\int_e \frac{\kappa}{h}[T][s]
+\int_{\Gamma_L}\frac{2\kappa}{h}Ts,
\]

com o termo da temperatura de entrada no lado direito. **Não é o SIPG de grau 1 do demo Poisson:** é um balanço conservativo DG0/volumes finitos em uma malha ortogonal. Não se deve transportar essa fórmula sem revisão para triângulos, malhas não ortogonais ou permeabilidade térmica anisotrópica.

**Tempo.** Euler implícito usa todos os fluxos em n+1. A velocidade é calculada uma única vez e permanece fixa. Cada passo térmico é um sistema linear. Essa escolha de tempo segue a estrutura do código térmico fornecido; o tutorial oficial de advecção serve de referência para os fluxos, não para seu integrador temporal explícito.

## 6. O que significa “referência linear”?

Com propriedades constantes, Darcy não depende de T. Resolvemos um sistema linear para (u,p), seguido de sistemas lineares para T com u fixada. Isso é **acoplamento em um sentido**.

Se u e T fossem tratados simultaneamente como incógnitas, o residual conteria o produto uT e não seria globalmente linear. A expressão “referência linear” descreve a resolução sequencial deste caso, não uma afirmação de linearidade conjunta desse produto.

Também não há equivalência entre: (a) solver convergiu; (b) massa/energia foram conservadas; (c) aproximação converge para a EDP; (d) constante inf-sup é uniformemente positiva. Cada afirmação exige sua própria evidência.

## 7. Primeiro experimento: como executar e interpretar

Com o terminal na pasta deste projeto:

```bash
conda activate firedrake
export OMP_NUM_THREADS=1
python demo/referencia_linear.py
```

Parâmetros padrão: N=16, dt solicitado=0.01, tempo final=0.5, kappa=0.01. O código ajusta dt para atingir exatamente o tempo final com um número inteiro de passos.

```bash
python demo/referencia_linear.py --n 8
python demo/referencia_linear.py --n 16 --dt 0.005
python test/verificar_referencia.py
```

O último comando executa N=4,8,16 e compara o transporte com uma montagem independente 1D. Cada execução cria uma nova pasta em `resultados/`, cujo nome aparece no terminal. Não é necessário importar ou instalar um novo pacote Python.

### Saídas

- `historico.csv`: tempo, integral de T, extremos, fluxos exteriores e resíduo do balanço.
- `campos_finais.csv`: centros das células, pressão e temperatura finais.
- Terminal: erro da velocidade, norma da divergência, erro da pressão e checagens térmicas.

O conteúdo térmico normalizado é \(E^n=\int_\Omega T_h^n\). O balanço verificado é

\[
\frac{E^{n+1}-E^n}{\Delta t}
+\int_{\partial\Omega}\left(u_h T_{\mathrm{up}}-\kappa\nabla T\right)\cdot n=0,
\]

com fluxo difusivo discretizado pelas transmissibilidades. Fluxo exterior negativo significa entrada de energia.

A solução é uniforme em y, por simetria dos dados. Isso é proposital: permite comparar o cálculo 2D com balanços 1D independentes e reduz as possibilidades de erro. O primeiro caso não demonstra comportamento térmico genuinamente bidimensional.

### Verificações automáticas

- Velocidade exata, divergência nula e pressão igual à média celular, até tolerância 1e-9.
- Erro L2 de pressão igual a h/sqrt(12), até tolerância 1e-9.
- Temperatura finita e entre 0 e 1, admitindo arredondamento 1e-10.
- Resíduo global do balanço térmico menor que 1e-8.
- No teste independente, temperatura comparada com rtol=atol=1e-10.

A referência 1D é **a mesma discretização construída de outra maneira**, não a solução exata da EDP térmica. Concordância verifica implementação; um estudo de erro temporal/espacial ainda será necessário. O erro de pressão pode ser medido exatamente já nesta etapa.

## 8. Próxima etapa: análise do acoplamento

Em um estado de referência comum, com propriedades constantes, o Jacobiano terá a estrutura

\[
J=\begin{pmatrix}A_D&0\\C&A_T\end{pmatrix}.
\]

A_D representa Darcy, A_T o transporte e C a sensibilidade da equação térmica às perturbações da velocidade. A pressão não entra diretamente na equação térmica incompressível com propriedades constantes, mas está ligada à velocidade no bloco Darcy.

Estudaremos a família de diagnóstico

\[
J_\eta=\begin{pmatrix}A_D&0\\\eta C&A_T\end{pmatrix},\qquad \eta\in\{0,0.5,1\}.
\]

Eta não é uma propriedade física: modifica o acoplamento **entre perturbações** no mesmo estado. Eta=0 é a referência algébrica desacoplada; eta=1 é o Jacobiano real do caso constante. Os autovalores ordinários da matriz triangular são os dos blocos diagonais, enquanto seus valores singulares podem depender de C. Não se presume que essa dependência seja monotônica.

### Normas e constante inf-sup

Se X é o espaço das perturbações e Y o dos testes, com matrizes de Gram simétricas positivas definidas M_X e M_Y:

\[
\beta_h=\inf_{z\ne0}\sup_{w\ne0}
\frac{|w^T J z|}{\sqrt{z^T M_Xz}\sqrt{w^T M_Yw}}
=\sigma_{\min}(M_Y^{-1/2}JM_X^{-1/2}).
\]

Uma escolha inicial a verificar é H(div) para velocidade, L2 para pressão e massa mais saltos difusivos para temperatura, incluindo o termo da fronteira Dirichlet. Os pesos e a eventual inclusão de dt precisam ser documentados antes das comparações. Para estudar eta, as normas, o estado e dt ficam fixos. Graus de liberdade essenciais devem ser eliminados consistentemente para não medir modos artificiais de contorno.

Mudar unidades, escalar linhas ou usar uma norma dependente do operador sem declarar isso altera a interpretação do indicador. Mesmo adimensional, a matriz precisa ser analisada em normas definidas; sua SVD euclidiana bruta não será chamada automaticamente de constante inf-sup do problema contínuo.

O algoritmo espectral antigo do ASCoT não será aplicado indiscriminadamente a este operador não simétrico. A implementação da SVD normalizada e a verificação de Jacobiano por diferenças finitas constituem trabalho futuro.

## 9. Extensão não linear opcional

Usar apenas \(\mu(T)=\exp(-\alpha T)\), mantendo K, capacidade e condutividade constantes. Alpha=0 recupera a referência; alpha>0 representa redução da viscosidade com aquecimento. Com pressão prescrita nos lados, a vazão pode responder à temperatura.

A forma monolítica passa a ter realimentação T→Darcy→T. Começar por alpha=0.5 e 1, continuar soluções a partir de alpha=0 e analisar o Jacobiano no estado convergido. Não reutilizar a solução u=(1,0) como exata nesse caso. Pontos de fluxo normal zero exigem cuidado na verificação de derivadas de abs(u·n) do upwind.

Essa etapa só entra no pôster se a referência e a análise linearizada já estiverem verificadas.

## 10. Plano de duas semanas e entregas

| Dias | Trabalho | Critério de conclusão |
|---|---|---|
| 1–3 | Entender e executar referência linear | Solução Darcy, balanços e teste independente aprovados |
| 4–6 | Jacobiano completo e normas | Derivadas conferidas por perturbações; espectro pequeno conferido por método direto |
| 7–9 | Refinamento e comparação em eta | Gráficos reproduzíveis, tabelas de parâmetros e interpretação |
| 10–11 | Viscosidade variável, se viável | Recuperar alpha=0 e verificar casos adicionais |
| 12–14 | Redação e pôster | Resultados separados de hipóteses; limitações explícitas |

Começar com N=4,8,12,16 para a parte espectral. Não combinar de imediato muitas malhas, tempos, propriedades e famílias: primeiro variar uma coisa de cada vez.

### Figuras planejadas

1. Esquema do domínio e perfil de temperatura da referência.
2. Constante inf-sup normalizada versus h, para os valores de eta.
3. Modo singular menos controlado ou comparação opcional de viscosidades.

Até existir a análise espectral, os únicos gráficos legitimamente disponíveis são campos/perfis e verificações de conservação/convergência. Não usar a palavra “estável” apenas porque o programa terminou.

## 11. Roteiro de leitura do código

1. Identifique N, h, dt e kappa. Diferencie dado físico adimensional de resolução numérica.
2. Localize V, Q, W e associe cada espaço a um campo.
3. Confira os dois termos divergência–pressão e o sinal do contorno de Darcy.
4. Explique por que a velocidade exata cabe em V, mas a pressão exata não cabe em Q.
5. Leia un_mais e un_menos e verifique qual temperatura entra no fluxo.
6. Explique os fatores kappa/h e 2*kappa/h usando as distâncias entre centros e parede.
7. Some os balanços celulares mentalmente: fluxos internos cancelam, sobram fronteira e acumulação.
8. Veja por que T_anterior só é atualizado depois de medir o balanço.
9. Execute primeiro N=4. Depois N=8 e N=16 e confira a redução do erro de pressão.
10. Antes da extensão, consiga explicar por que este programa resolve dois blocos lineares, mas ainda não mede a estabilidade do trio.

## 12. Fontes e relação com os códigos existentes

- ASCoT original e `ASCoT_Firedrake`: organização simples de demos, espaços mistos, formas e motivação das constantes de estabilidade. O original permanece intacto.
- `dg0_sfi_spe10.py` e `dg0_monolitic_spe10.py`: motivação Darcy–energia, Euler implícito, fluxos upwind e balanços. O monolítico usa reconstrução como quarta incógnita; essa complexidade foi removida pela escolha da geometria.
- [Firedrake — sistemas mistos/Poisson](https://www.firedrakeproject.org/firedrake/notebooks/05-mixed-poisson.html): espaços mistos, convenção de graus RT e estrutura variacional.
- [Firedrake — advecção DG com upwind](https://www.firedrakeproject.org/demos/DG_advection.py.html): construção de fluxos internos e de entrada/saída. O exemplo oficial usa outro integrador temporal.
- [SLEPc — decomposição em valores singulares](https://slepc.upv.es/release/documentation/manual/svd.html): base computacional para a etapa espectral futura.

Antes da submissão, a introdução do pôster deverá receber a bibliografia acadêmica específica de elementos mistos e estabilidade inf-sup, além da referência original do ASCoT. Este guia é um plano metodológico e uma documentação verificável da primeira etapa, não uma revisão bibliográfica completa.
