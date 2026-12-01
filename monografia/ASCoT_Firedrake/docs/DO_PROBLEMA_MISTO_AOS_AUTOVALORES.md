# Do problema misto ao problema de autovalor

## Caderno de álgebra para estudar o ASCoT

**Aplicação:** `ASCoT_Firedrake/demo/analise_mixedlaplace.py` e `demo/mixedlaplace.py`.

**Objetivo:** conseguir reconstruir à mão a passagem

\[
\text{equações} \longrightarrow \text{formas fracas} \longrightarrow
\text{bases e matrizes} \longrightarrow \text{inf-sup}
\longrightarrow \text{autovalores}.
\]

Este material trata da **condição inf-sup de Brezzi para o acoplamento velocidade–pressão**. Não deriva a coercividade, nem o teste de Babuška do sistema térmico não simétrico. Todos os exemplos são reais; o símbolo T sobrescrito indica transposta.

Sugestão: faça três sessões. Na primeira, leia as seções 1–5 e monte os blocos. Na segunda, refaça as seções 6–10 e o exemplo 4×4. Na terceira, monte as integrais do triângulo e relacione as contas às figuras.

---

## 1. Primeiro, separar duas perguntas

**Resolver o problema físico:** dados fontes e condições de contorno, encontrar velocidade e pressão. Isso leva a um sistema linear com lado direito conhecido.

**Testar a estabilidade dos espaços:** investigar se uma pressão pode ficar quase invisível ao acoplamento com a velocidade. Isso leva a uma minimização e, depois, a um problema de autovalores.

As matrizes dessas duas perguntas não são idênticas. Em particular, a matriz do produto interno de H(div), usada no teste, não é apenas a matriz do termo físico de resistência de Darcy.

Não interpretaremos um autovetor como a pressão produzida por uma fonte física: ele é uma direção de perturbação.

## 2. Equações e sinais: de onde vem o problema misto?

Considere Darcy homogêneo, com coeficientes normalizados:

\[
u+\nabla p=0,\qquad \nabla\cdot u=f.
\tag{1}
\]

Escolhemos funções de teste vetoriais v e escalares q. Multiplicamos a primeira equação por v e integramos:

\[
\int_\Omega u\cdot v+\int_\Omega\nabla p\cdot v=0.
\]

A integração por partes dá

\[
\int_\Omega\nabla p\cdot v
=-\int_\Omega p\,\nabla\cdot v
+\int_{\partial\Omega}p\,v\cdot n.
\]

Logo, incorporando os dados de contorno a um funcional F,

\[
a(u,v)-b(v,p)=F(v),\qquad b(u,q)=G(q),
\tag{2}
\]

onde

\[
a(u,v)=\int_\Omega u\cdot v,\qquad
b(v,q)=\int_\Omega q\,\nabla\cdot v,
\qquad G(q)=\int_\Omega fq.
\]

Se a pressão é prescrita em uma fronteira, sua contribuição em F é
\(-\int p_D v\cdot n\). Fluxos essenciais são incorporados aos espaços, usando um levantamento quando não forem homogêneos.

### Por que às vezes aparecem dois sinais positivos?

Defina \(\pi=-p\). A mesma formulação fica

\[
a(u,v)+b(v,\pi)=F(v),\qquad b(u,q)=G(q).
\tag{3}
\]

É uma convenção simétrica de ponto de sela. Também se pode multiplicar a segunda equação por -1 e conservar o nome da pressão física. O importante é não trocar sinais no meio da conta sem declarar a mudança.

O ASCoT recebe as formas a e b e constrói problemas auxiliares de estabilidade. O sinal global de b não muda a constante inf-sup, pois ela depende da intensidade do acoplamento. A partir de agora, **p designa genericamente um campo escalar de teste do acoplamento**, e não necessariamente a pressão física da equação (1).

## 3. Quais são os espaços e as normas?

No demo:

\[
V_h\subset H(\mathrm{div};\Omega),\qquad Q_h\subset L^2(\Omega).
\]

Lembrete:

\[
H(\mathrm{div};\Omega)=\{v\in[L^2(\Omega)]^d:\nabla\cdot v\in L^2(\Omega)\}.
\]

Usamos os produtos internos

\[
m_V(u,v)=\int_\Omega u\cdot v+
\int_\Omega(\nabla\cdot u)(\nabla\cdot v),
\tag{4}
\]

\[
m_Q(p,q)=\int_\Omega pq.
\tag{5}
\]

Portanto,

\[
\|v\|_V^2=m_V(v,v),\qquad \|q\|_Q^2=m_Q(q,q).
\]

Atenção à diferença:

\[
\underbrace{a(u,v)}_{\text{termo físico}}=\int u\cdot v,
\qquad
\underbrace{m_V(u,v)}_{\text{norma do teste}}=\int u\cdot v+\int\mathrm{div}(u)\mathrm{div}(v).
\]

**Neste demo não são impostas condições essenciais nem média zero à pressão.** Uma formulação com outros contornos terá outros espaços admissíveis. Não se deve remover um modo constante por hábito.

## 4. Escrever as funções em bases

Escolha bases independentes:

\[
V_h=\mathrm{span}\{\phi_1,\ldots,\phi_{n_v}\},\qquad
Q_h=\mathrm{span}\{\psi_1,\ldots,\psi_{n_q}\}.
\]

As funções são combinações lineares:

\[
u_h=\sum_{j=1}^{n_v}U_j\phi_j,\quad
v_h=\sum_{i=1}^{n_v}V_i\phi_i,
\]

\[
p_h=\sum_{j=1}^{n_q}P_j\psi_j,\quad
q_h=\sum_{i=1}^{n_q}Q_i\psi_i.
\]

Letras minúsculas representam funções; maiúsculas representam vetores de coeficientes. U não é a função u inteira, mas sua representação em uma base.

### 4.1 Matriz de velocidade

Defina

\[
(M_V)_{ij}=m_V(\phi_j,\phi_i).
\]

Substituindo as expansões:

\[
m_V(u_h,v_h)
=\sum_i\sum_j V_i(M_V)_{ij}U_j
=V^TM_VU.
\tag{6}
\]

### 4.2 Matriz de pressão

\[
(M_Q)_{ij}=m_Q(\psi_j,\psi_i),\qquad
m_Q(p_h,q_h)=Q^TM_QP.
\tag{7}
\]

### 4.3 Matriz de divergência

Defina

\[
D_{ij}=b(\phi_j,\psi_i)
=\int_\Omega\psi_i\,\nabla\cdot\phi_j.
\tag{8}
\]

A linha i corresponde ao **teste de pressão**; a coluna j corresponde à **velocidade**. Logo,

\[
D\in\mathbb R^{n_q\times n_v}.
\]

Temos

\[
b(u_h,q_h)=Q^TDU,
\qquad b(v_h,p_h)=P^TDV=V^TD^TP.
\tag{9}
\]

A transposta surge ao escrever o mesmo escalar com o vetor do teste à esquerda. Não é uma regra arbitrária do software.

### Quadro de dimensões

| Objeto | Dimensão |
|---|---|
| U,V | n_v × 1 |
| P,Q | n_q × 1 |
| M_V | n_v × n_v |
| M_Q | n_q × n_q |
| D | n_q × n_v |
| D^T | n_v × n_q |

Use este quadro para conferir cada multiplicação à mão.

## 5. Montagem do sistema físico: uma etapa intermediária

Para a convenção simétrica (3), a matriz física é

\[
\begin{pmatrix}
K&D^T\\D&0
\end{pmatrix}
\begin{pmatrix}U\\\Pi\end{pmatrix}
=
\begin{pmatrix}F\\G\end{pmatrix},
\qquad K_{ij}=a(\phi_j,\phi_i).
\tag{10}
\]

No Darcy normalizado, K é a matriz de massa vetorial. O bloco inferior direito é zero porque a conservação incompressível não possui um termo de pressão–pressão.

**O problema espectral usará M_V no lugar de K.** Ele examina b em relação às normas (4)–(5), não resolve novamente o sistema físico com fontes.

### Como se passa de matrizes locais a globais?

Em cada célula calculam-se integrais locais. Se E_K e F_K extraem os coeficientes locais de velocidade e pressão a partir dos globais, então

\[
M_V=\sum_K E_K^T M_V^K E_K,\quad
M_Q=\sum_K F_K^T M_Q^K F_K,\quad
D=\sum_K F_K^T D^K E_K.
\tag{11}
\]

Entradas que compartilham o mesmo grau de liberdade global são somadas. Para RT, as bases incluem transformações de Piola e orientações das faces; E_K deve respeitar essas orientações. Para entender primeiro a álgebra, usaremos bases CG1 explícitas no exemplo do triângulo.

## 6. A definição de inf-sup escrita em coeficientes

A constante discreta é

\[
\beta_h=\inf_{p_h\ne0}\sup_{v_h\ne0}
\frac{|b(v_h,p_h)|}{\|v_h\|_V\|p_h\|_Q}.
\tag{12}
\]

O módulo pode ser omitido no supremo real, porque v e -v são ambos admissíveis. Ele ajuda a enxergar que medimos a intensidade do acoplamento.

Em coordenadas:

\[
\beta_h=\inf_{P\ne0}\sup_{V\ne0}
\frac{|P^TDV|}{\sqrt{V^TM_VV}\sqrt{P^TM_QP}}.
\tag{13}
\]

Interpretação: para cada pressão P, procuramos a velocidade que melhor a detecta. Depois procuramos a pressão mais difícil de detectar.

## 7. Resolver o supremo: a etapa central

Fixe P. Defina

\[
R=M_V^{-1}D^TP,
\quad\text{ou, equivalentemente, resolva}\quad M_VR=D^TP.
\tag{14}
\]

Como M_V é simétrica positiva definida,

\[
P^TDV=(D^TP)^TV=(M_VR)^TV=R^TM_VV.
\]

Aplicando Cauchy–Schwarz no produto interno de M_V:

\[
|R^TM_VV|\le\sqrt{R^TM_VR}\sqrt{V^TM_VV}.
\]

Dividindo pela norma de V:

\[
\frac{|P^TDV|}{\sqrt{V^TM_VV}}\le\sqrt{R^TM_VR}.
\]

Se R≠0, a igualdade é atingida por V=R, ou por qualquer múltiplo não nulo dele. Se R=0, o numerador é zero para toda velocidade e o supremo é zero.

Finalmente,

\[
R^TM_VR=P^TDM_V^{-1}D^TP.
\]

Concluímos que

\[
\sup_{V\ne0}\frac{|P^TDV|}{\sqrt{V^TM_VV}}
=\sqrt{P^TDM_V^{-1}D^TP}.
\tag{15}
\]

**Pausa para a conta:** substitua R da equação (14) e confira por que aparece apenas uma inversa de M_V no resultado, não duas.

## 8. O ínfimo vira um quociente de Rayleigh

Defina

\[
S=DM_V^{-1}D^T.
\tag{16}
\]

A matriz S é simétrica e semidefinida positiva, pois

\[
P^TSP=(D^TP)^TM_V^{-1}(D^TP)\ge0.
\]

Substituindo (15) na definição:

\[
\boxed{\beta_h^2=\min_{P\ne0}\frac{P^TSP}{P^TM_QP}.}
\tag{17}
\]

Elevamos ao quadrado porque as quantidades são não negativas. O quociente não muda se multiplicarmos P por um escalar não nulo. Podemos impor

\[
P^TM_QP=1.
\]

O problema passa a ser minimizar P^TSP sob essa restrição. Introduza

\[
\mathcal L(P,\lambda)=P^TSP-\lambda(P^TM_QP-1).
\]

Derivando em P:

\[
\nabla_P\mathcal L=2SP-2\lambda M_QP=0.
\]

Logo,

\[
\boxed{SP=\lambda M_QP.}
\tag{18}
\]

Multiplicando por P^T e usando a normalização:

\[
\lambda=P^TSP.
\]

O mínimo é o menor autovalor generalizado. Portanto,

\[
\boxed{\beta_h=\sqrt{\lambda_{\min}}.}
\tag{19}
\]

É por isso que o gráfico dos autovalores não é diretamente o gráfico das constantes: há uma raiz quadrada.

### Uma conferência útil neste problema

\[
|b(v,p)|\le\|\nabla\cdot v\|_{L^2}\|p\|_{L^2}
\le\|v\|_{H(\mathrm{div})}\|p\|_{L^2}.
\]

Logo, todos os autovalores finitos de (18) estão entre 0 e 1, em aritmética exata e com estas normas. Isso explica a escala do espectro produzido pelo demo. Essa observação é específica das normas adotadas.

## 9. Como surge o problema misto do ASCoT?

Formar S pode torná-la densa. É possível conservar uma formulação mista esparsa. Defina um vetor auxiliar

\[
U=-M_V^{-1}D^TP.
\tag{20}
\]

Então

\[
M_VU+D^TP=0.
\tag{21}
\]

Além disso, usando (18),

\[
DU=-DM_V^{-1}D^TP=-SP=-\lambda M_QP.
\tag{22}
\]

Agrupando:

\[
\boxed{
\underbrace{\begin{pmatrix}M_V&D^T\\D&0\end{pmatrix}}_A
\underbrace{\begin{pmatrix}U\\P\end{pmatrix}}_z
=
\lambda
\underbrace{\begin{pmatrix}0&0\\0&-M_Q\end{pmatrix}}_B
\underbrace{\begin{pmatrix}U\\P\end{pmatrix}}_z.
}
\tag{23}
\]

O sinal negativo em B é necessário com essa definição de U. Eliminando U, os dois sinais negativos se cancelam e recuperamos S P=λ M_Q P, com λ não negativo.

O vetor U aqui é auxiliar. Ele é o oposto da direção maximizadora R da seção 7; isso não afeta o supremo com módulo. Não é a velocidade física de uma solução forçada de Darcy.

### Volta à linguagem das formas

As equações (21)–(22), testadas por V e Q, são

\[
m_V(u,v)+b(v,p)+b(u,q)=-\lambda m_Q(p,q).
\tag{24}
\]

No código original da condição de Brezzi:

```python
lhs = m(v, u) + b(v, p) + b(u, q)
rhs = -n(q, p)
```

No demo de análise, expandimos exatamente esses termos:

```python
lhs = (inner(u, v) + div(u)*div(v)
       + div(v)*p + div(u)*q)*dx
rhs = -p*q*dx
```

Aqui `n` na primeira versão é o nome de um produto interno de pressão, não a normal da fronteira.

## 10. Zeros, infinitos e constante reduzida

### 10.1 Autovalor zero: existe uma pressão invisível

\[
SP=0\quad\Longleftrightarrow\quad D^TP=0.
\tag{25}
\]

Para demonstrar o sentido não imediato, multiplique por P^T:

\[
0=P^TSP=(D^TP)^TM_V^{-1}(D^TP).
\]

A positividade definida de M_V^{-1} implica D^TP=0. Portanto,

\[
b(v_h,p_h)=P^TDV=0\quad\text{para todo }v_h.
\]

Se P≠0, a pressão não é detectada por nenhuma velocidade admissível. Nesse espaço, β_h=0.

Um núcleo de dimensão 2 produz dois modos independentes, mas a escolha da base desse núcleo não é única. Não espere que cada figura individual seja idêntica após mudar o solver.

### Da igualdade exata à classificação numérica

No papel, “zero” significa exatamente zero. No ASCoT do demo, usa-se o critério
|λ|<1e-5, aplicado antes da raiz quadrada. Isso é uma decisão numérica, não uma
prova de que todo autovalor abaixo do limiar seja matematicamente nulo. Valores
como -4e-16 podem resultar de arredondamento. Em um estudo de refinamento,
convém registrar o limiar e distinguir modos exatamente nulos de modos
positivos que ficaram pequenos. Os autovalores brutos são salvos no CSV.

### 10.2 Menor autovalor positivo: um problema diferente

Se excluirmos o núcleo, podemos definir

\[
\beta_{h,\mathrm{red}}=\sqrt{\min\{\lambda_i:\lambda_i>0\}}.
\]

A interpretação adequada é a restrição ao complemento M_Q-ortogonal do núcleo. Não é a constante do espaço completo. Ter β_red>0 não elimina a instabilidade causada pelos modos nulos.

### 10.3 Por que B é singular?

B não tem bloco de velocidade. Logo, todo vetor (U,0) pertence ao seu núcleo. Não se pode inverter B e montar B^{-1}A.

Neste caso específico, M_V e M_Q são invertíveis e

\[
\det(A-\lambda B)=\det(M_V)\det(\lambda M_Q-S).
\tag{26}
\]

O lápis tem dimensão n_v+n_q, mas esse polinômio tem grau n_q. O lápis é regular e possui n_q autovalores finitos e n_v infinitos, contando multiplicidades. **B singular não significa, por si só, que o lápis seja singular.**

Os infinitos não são instabilidades físicas adicionais; resultam da formulação auxiliar. O problema reduzido (18) contém exatamente os autovalores finitos relevantes.

O algoritmo do demo usa QZ/LAPACK em A,B para conferir os finitos e contar os infinitos. Usa `eigh(S, Mq)` para obter os modos normalizados de pressão.

## 11. Exemplo inteiramente à mão: matrizes 2×2 e lápis 4×4

Este exemplo é algébrico: os números são escolhidos para tornar as contas pequenas, não foram extraídos da malha do demo.

Considere

\[
M_V=\begin{pmatrix}2&0\\0&3\end{pmatrix},\qquad
M_Q=\begin{pmatrix}1&0\\0&4\end{pmatrix},\qquad
D=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
\]

### Passo A: calcular S

\[
M_V^{-1}=\begin{pmatrix}1/2&0\\0&1/3\end{pmatrix},
\qquad
S=DM_V^{-1}D^T=\begin{pmatrix}1/2&0\\0&0\end{pmatrix}.
\]

Escrever a inversa à mão é útil neste exemplo diagonal. No código, usaríamos uma solução linear.

### Passo B: escrever o quociente

Para P=(p_1,p_2)^T:

\[
\frac{P^TSP}{P^TM_QP}
=\frac{p_1^2/2}{p_1^2+4p_2^2}.
\]

Escolhendo p_1=0 e p_2≠0, o quociente é zero. Portanto, β=0 sem sequer precisar resolver o problema de autovalores.

### Passo C: calcular os autovalores

\[
\begin{pmatrix}1/2&0\\0&0\end{pmatrix}
\begin{pmatrix}p_1\\p_2\end{pmatrix}
=\lambda
\begin{pmatrix}1&0\\0&4\end{pmatrix}
\begin{pmatrix}p_1\\p_2\end{pmatrix}.
\]

Linha a linha:

\[
\tfrac12p_1=\lambda p_1,\qquad 0=4\lambda p_2.
\]

Assim, λ_1=0 e λ_2=1/2. Temos

\[
\beta=0,\qquad \beta_{\mathrm{red}}=1/\sqrt2.
\]

### Passo D: normalizar os modos

O modo nulo normalizado é P_1=(0,1/2)^T, pois

\[
P_1^TM_QP_1=4(1/2)^2=1.
\]

O modo positivo normalizado é P_2=(1,0)^T. O vetor auxiliar correspondente é

\[
U_2=-M_V^{-1}D^TP_2=(-1/2,0)^T.
\]

### Passo E: montar A e B e conferir

Na ordem (u_1,u_2,p_1,p_2):

\[
A=\begin{pmatrix}
2&0&1&0\\0&3&0&0\\1&0&0&0\\0&0&0&0
\end{pmatrix},\qquad
B=\begin{pmatrix}
0&0&0&0\\0&0&0&0\\0&0&-1&0\\0&0&0&-4
\end{pmatrix}.
\]

Para z_2=(-1/2,0,1,0)^T:

\[
Az_2=(0,0,-1/2,0)^T,
\quad Bz_2=(0,0,-1,0)^T,
\]

portanto Az_2=(1/2)Bz_2. Para z_1=(0,0,0,1/2)^T, Az_1=0: é o modo finito λ=0.

Por fim,

\[
\det(A-\lambda B)=24\lambda(\lambda-1/2).
\]

Há dois autovalores finitos e dois infinitos. Observe: A também é singular por causa do modo nulo, mas o determinante do lápis não é identicamente zero.

### Passo F: retirar o modo invisível mudando D

Mantenha as normas e troque somente D por I_2. Agora

\[
S=\mathrm{diag}(1/2,1/3).
\]

Os autovalores generalizados são

\[
\lambda_1=\frac{1/3}{4}=\frac1{12},\qquad
\lambda_2=\frac{1/2}{1}=\frac12.
\]

Logo,

\[
\beta=1/\sqrt{12}\approx0.288675.
\]

Se você tivesse esquecido M_Q e calculado os autovalores ordinários de S, obteria 1/3 e 1/2, que são os números errados para estas normas. Essa é a razão concreta para o problema ser generalizado.

## 12. Exemplo de montagem por integrais: um triângulo

Agora os números vêm de elementos finitos. Use somente o triângulo

\[
K=\{(x,y):x\ge0,\ y\ge0,\ x+y\le1\},\qquad |K|=1/2.
\]

Para velocidade, use P1 vetorial; para pressão, P0. Não aplique restrições de contorno. Este é um problema de uma célula, não uma reprodução do par CG1/CG1 no quadrado.

### 12.1 Bases explícitas

As funções nodais escalares são

\[
N_1=1-x-y,\quad N_2=x,\quad N_3=y.
\]

Escolha a ordem vetorial

\[
\phi_1=(N_1,0),\ \phi_2=(N_2,0),\ \phi_3=(N_3,0),
\]
\[
\phi_4=(0,N_1),\ \phi_5=(0,N_2),\ \phi_6=(0,N_3).
\]

A única base de pressão é ψ_1=1. As divergências são constantes:

\[
g=\begin{pmatrix}-1&1&0&-1&0&1\end{pmatrix}^T.
\]

### 12.2 Integrais que você pode conferir

A fórmula de integração é

\[
\int_K F(x,y)\,dxdy=\int_0^1\int_0^{1-x}F(x,y)\,dy\,dx.
\]

Por exemplo,

\[
\int_K x^2=\int_0^1x^2(1-x)dx=\frac13-\frac14=\frac1{12},
\]

\[
\int_K xy=\frac12\int_0^1x(1-x)^2dx=\frac1{24}.
\]

Assim, a massa escalar é

\[
M=\frac1{24}\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}.
\]

A massa vetorial é diag(M,M). O termo de divergência é

\[
\int_K(\nabla\cdot\phi_i)(\nabla\cdot\phi_j)
=\frac12g_i g_j.
\]

Portanto,

\[
M_V=\mathrm{diag}(M,M)+\frac12gg^T,
\quad D=\frac12g^T,
\quad M_Q=[1/2].
\tag{27}
\]

### 12.3 Montar todas as entradas de M_V

Para evitar contas com frações em cada linha, escreva M_V=H/24:

\[
H=\begin{pmatrix}
14&-11&1&12&0&-12\\
-11&14&1&-12&0&12\\
1&1&2&0&0&0\\
12&-12&0&14&1&-11\\
0&0&0&1&2&1\\
-12&12&0&-11&1&14
\end{pmatrix}.
\]

Exemplo: a entrada (1,2) é 1/24 + (1/2)(-1)(1) = -11/24. Entradas negativas fora da diagonal não contradizem positividade definida.

### 12.4 Calcular S sem inverter uma matriz 6×6

Observe que

\[
g^Tg=4,\qquad \mathrm{diag}(M,M)g=\frac1{24}g.
\]

Então

\[
M_Vg=\frac1{24}g+\frac12g(g^Tg)
=\frac{49}{24}g.
\]

Consequentemente,

\[
M_V^{-1}g=\frac{24}{49}g.
\]

Agora,

\[
S=\frac12g^T\left(\frac{24}{49}g\right)\frac12
=\frac14\frac{24}{49}\,4=\frac{24}{49}.
\]

O problema reduzido tem uma única incógnita P:

\[
\frac{24}{49}P=\lambda\frac12P.
\]

Logo,

\[
\boxed{\lambda=\frac{48}{49},\qquad
\beta=\sqrt{\frac{48}{49}}\approx0.989743.}
\]

Para norma L2 de pressão igual a 1, P=√2. O vetor auxiliar é

\[
U=-\frac{12\sqrt2}{49}g.
\]

Confira: DU=-24√2/49 e -λM_QP=-24√2/49. As duas contas coincidem.

### 12.5 O lápis 7×7, sem esconder os blocos

Use z=(U_1,...,U_6,P)^T. Então

\[
A=\begin{pmatrix}
H/24&g/2\\g^T/2&0
\end{pmatrix},\qquad
B=\mathrm{diag}(0,0,0,0,0,0,-1/2).
\]

Há um autovalor finito, 48/49, e seis infinitos. Você pode montar cada entrada usando H e g acima e multiplicar pelo z indicado.

Este exemplo demonstra montagem e álgebra. Um resultado positivo em uma única célula **não prova estabilidade uniforme de uma família global de elementos**.

## 13. Ler o demo de análise depois das contas

| Linha conceitual do código | Conta no papel |
|---|---|
| `lhs = ...` | Forma (24), lado esquerdo |
| `rhs = -p*q*dx` | Bloco -M_Q em B |
| `assemble(...).petscmat` | Soma das contribuições locais |
| índices dos campos PETSc | Organização em U primeiro, P depois |
| `Mv`, `D`, `Mq` | Blocos das equações (6)–(8) |
| `X = la.solve(Mv, D.T, assume_a="pos")` | Resolver M_V X=D^T |
| `S = D @ X` | S=D M_V^{-1}D^T |
| `la.eigh(S, Mq)` | Problema (18), modos M_Q-ortonormais |
| `z = np.vstack([-X @ modos, modos])` | Reconstrução (20) |
| `A @ z - (B @ z)*valores` | Resíduo Az-λBz |
| `sqrt(lambda)` | Constante β |

A simetrização numérica S←(S+S^T)/2 remove assimetria de arredondamento; na álgebra exata ela é desnecessária. O script confere também o espectro de A,B por QZ e as constantes calculadas pelo ASCoT/SLEPc.

## 14. Relacionar as contas às quatro figuras

**Matrizes:** procure o bloco de pressão nulo em A e o bloco de velocidade nulo em B. Uma figura de esparsidade não informa sozinha se os espaços são estáveis.

**Espectro:** autovalores próximos de zero significam pressões pouco controladas. Zeros e infinitos têm origens diferentes e não devem ser misturados.

**Constantes:** o gráfico de β usa a raiz do menor autovalor, incluindo zeros. O gráfico reduzido exclui zeros. Para CG1/CG1, o demo detectou dois zeros em todas as cinco malhas; por isso, β=0 mesmo que a constante reduzida seja positiva.

**Modos de pressão:** são os coeficientes P convertidos em uma função \(p_h=\sum P_i\psi_i\). A normalização é P^TM_QP=1. O sinal pode ser invertido sem mudar o modo; bases diferentes do mesmo núcleo também são válidas.

No par RT1/DG0, β ficou aproximadamente entre 0.97682 e 0.97566 nas malhas testadas. Isso é evidência numérica para esse conjunto de espaços, normas e contornos; uma demonstração de estabilidade uniforme exige argumentos adicionais.

## 15. Exercícios para refazer sem olhar a solução

1. Se D tem 3 linhas e 8 colunas, quais são as dimensões de M_V, M_Q, S, A e B?
2. Expanda b(v_h,p_h) em somatórios e obtenha V^TD^TP.
3. Na seção 7, prove que V=R atinge o supremo quando R≠0.
4. Refaça a eliminação de U em (23). O que acontece com o sinal se o bloco de B fosse +M_Q?
5. No exemplo 4×4 original, calcule o quociente para P=(1,1)^T. Compare com o mínimo.
6. No exemplo com D=I_2, use incorretamente M_Q=I_2 e identifique o valor que obteria para β. Por que ele não vale para a norma original?
7. No triângulo, calcule M_V(2,6), D(1,4) e M_Q(1,1), usando índices a partir de 1.
8. Calcule b(v,p) para o modo nulo da seção 11 e uma velocidade arbitrária V=(a,b)^T.
9. Se D é multiplicada por c≠0, mantendo as normas, como mudam λ e β?
10. Um gráfico mostra β_red≈0.3 e dois modos nulos. Qual é β do espaço completo?

### Respostas para conferência

1. M_V: 8×8; M_Q e S: 3×3; A e B: 11×11.
2. \(b(v_h,p_h)=\sum_i\sum_jP_iD_{ij}V_j=P^TDV=V^TD^TP\).
3. Numerador igual a R^TM_VR; dividindo por sua raiz resulta em \(\sqrt{R^TM_VR}\).
4. Com +M_Q, obteria S P=-λ M_QP; os autovalores finitos não nulos mudariam de sinal.
5. (1/2)/(1+4)=1/10. Não é o mínimo: P=(0,1) dá zero.
6. Obteria √(1/3), em vez de √(1/12); mudou o peso da segunda direção de pressão.
7. M_V(2,6)=12/24=1/2; D(1,4)=-1/2; M_Q(1,1)=1/2.
8. Zero, pois D^T(0,1/2)^T=0.
9. S é multiplicada por c²; λ por c²; β por |c|.
10. β=0.

## 16. O que guardar em uma folha de resumo

\[
D_{ij}=\int\psi_i\,\nabla\cdot\phi_j,
\quad (M_V)_{ij}=m_V(\phi_j,\phi_i),
\quad (M_Q)_{ij}=m_Q(\psi_j,\psi_i).
\]

\[
\beta_h^2=\min_{P\ne0}\frac{P^TDM_V^{-1}D^TP}{P^TM_QP}.
\]

\[
DM_V^{-1}D^TP=\lambda M_QP,
\qquad \beta_h=\sqrt{\lambda_{\min}}.
\]

\[
\begin{pmatrix}M_V&D^T\\D&0\end{pmatrix}
\begin{pmatrix}U\\P\end{pmatrix}
=\lambda
\begin{pmatrix}0&0\\0&-M_Q\end{pmatrix}
\begin{pmatrix}U\\P\end{pmatrix},
\qquad U=-M_V^{-1}D^TP.
\]

**Lembretes:** a norma determina as matrizes de Gram; λ é β²; modo nulo não é autovalor infinito; constante reduzida não substitui a completa; o problema espectral não é uma simulação física com fontes.

## 17. Fontes e conferência das contas

Este caderno apresenta derivações próprias, passo a passo, consistentes com `ascot/conditions.py`, `ascot/space_factory.py` e `demo/analise_mixedlaplace.py` da versão local. Os dois exemplos pequenos foram conferidos por aritmética simbólica exata, incluindo os determinantes dos lápis e o resultado 48/49 do triângulo. Não há arredondamento nessas identidades.

Para contextualizar o método e o tratamento computacional:

- [ASCoT — código e descrição do projeto](https://github.com/florianwechsung/ASCoT): teste automatizado das condições de estabilidade por problemas de autovalores.
- [FEniCS Book](https://fenicsproject.org/pub/book/book/fenics-book-2011-06-14.pdf): capítulo intitulado *Automated testing of saddle point stability conditions*. A numeração varia entre versões do livro.
- [SLEPc — problemas de autovalores](https://slepc.upv.es/release/documentation/manual/eps.html): formulações generalizadas e escolha de solvers.
- [SLEPc — transformações espectrais](https://slepc.upv.es/release/documentation/manual/st.html): particularidades dos problemas generalizados com segunda matriz singular.

As figuras e números da malha do quadrado pertencem ao demo executado; os exemplos 4×4 e do triângulo são exercícios didáticos separados e não devem ser apresentados como seus dados de malha.
