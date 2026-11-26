# ASCoT — portabilidade para Firedrake

Esta pasta é uma cópia independente do ASCoT 1.2.0 fornecido em `../ASCoT`.
As formas variacionais, graus, famílias, malhas, parâmetros físicos e regras de
classificação foram mantidos. Não é uma reformulação matemática do ASCoT.
O README original e as licenças foram preservados como documentação histórica.

## Executar no ambiente existente

```bash
conda activate firedrake
cd /home/victorcunha/Documentos/repository/elementos-finitos/monografia/ASCoT_Firedrake
bash run.sh                         # suíte completa, incluindo os sete demos
bash run.sh demo/poisson.py         # um demo individual
bash run.sh test/test_numerics.py   # verificações numéricas pequenas
```

Não é necessário instalar o pacote: `run.sh` acrescenta esta pasta ao PYTHONPATH.
O script usa o Python ativo e remove PETSC_DIR/PETSC_ARCH/SLEPC_DIR somente do
subprocesso. Na sessão examinada, essas variáveis apontavam para outra instalação
PETSc. Não modifica o Conda, o shell do usuário ou a pasta original.

Alternativa para executar diretamente:

```bash
conda activate firedrake
unset PETSC_DIR PETSC_ARCH SLEPC_DIR
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
python demo/poisson.py
```

## Alterações necessárias

- Imports DOLFIN substituídos por Firedrake; `Parameters` existente no Firedrake
  conserva os parâmetros originais, inclusive deslocamentos espectrais.
- Montagem com `assemble(...).petscmat` e solução com `slepc4py`. Mantém-se o
  problema generalizado não hermitiano, inclusive quando a segunda matriz é
  singular. Krylov–Schur/shift-and-invert usa LU/MUMPS, tolerância 1e-10 e até
  10000 iterações. Há falha explícita se não houver convergência.
- O caminho LAPACK/espectro completo usa SciPy/QZ e conserva autovalores infinitos
  até a filtragem original. Esse caminho é **serial**, como a validação feita.
  Não se afirma suporte validado à execução MPI com múltiplos processos.
- Mantidos os filtros originais: parte imaginária <0.001 inicialmente, <0.1 no
  recálculo completo, eps=1e-5, limite 1e10 e os critérios de decaimento.
- `mesh.hmax()` substituído pelo máximo global de `CellDiameter`.
- Diagonal `right` explicitada para reproduzir o padrão DOLFIN; o padrão
  Firedrake é `left`. Meshas, graus e números de refinamentos não foram reduzidos.
- Hodge e Reissner–Mindlin aplicam condições homogêneas aos subespaços do espaço
  misto original. Ambas as matrizes continuam com diagonal 1 nos graus restritos,
  preservando os autovalores de contorno 1 do procedimento antigo. A eliminação
  adicional das colunas pelo Firedrake não altera o espectro do bloco livre.
- Os enriquecimentos CG+Bubble de Reissner–Mindlin são construídos no elemento
  UFL, pois a soma de FunctionSpaces não é a API Firedrake correspondente.
- O tamanho de célula de Reissner–Mindlin vem do domínio do argumento da forma.
  Isso evita o `mesh` que vazava da compreensão no Python 2 e fica indefinido
  no Python 3; a expressão de alpha e a espessura 0.001 foram mantidas.
- `map(None, values)` virou identidade explícita, reproduzindo a intenção do
  código Python 2. Aplicar `map(None, ...)` no Python 3 causava TypeError.
- Executor de testes usa o mesmo interpretador, funciona de qualquer diretório,
  registra logs e retorna erro em falha, timeout ou divergência de referência.
  `setup.py` usa setuptools e o nome de distribuição `firedrake-ascot`; o nome
  de importação `ascot` permanece. Não se deve misturar os dois backends no mesmo
  processo/PYTHONPATH.

## Validação e limites de fidelidade

`test/test_numerics.py` compara as sete formulações em malhas pequenas usando
SLEPc e LAPACK, verifica resíduos do problema generalizado, testa coercividade
RT/DG e compara o espectro CG1/CG1 com uma montagem independente por fórmulas de
triângulos (sem UFL). Também testa a filtragem e o tamanho de malha.

`test/test.py` executa os sete demos nas malhas e parâmetros originais, a suíte
numérica e `test/book.py`. As referências em `test/references` são resultados
**desta portabilidade Firedrake**, não resultados históricos DOLFIN. A comparação
aceita arredondamento dos números impressos (rtol=5e-4, atol=1e-8), mas exige os
mesmos rótulos e classificações. As comparações espectrais pequenas usam
limiar absoluto 2e-7; a montagem independente usa rtol=1e-10, atol=1e-12.
Logs de cada execução ficam em `test/output`.

O original entregue não contém referências históricas e não há DOLFIN funcional
no ambiente usado. Portanto, a equivalência bit a bit com a execução histórica
**não foi demonstrada**. Preservação de formas e parâmetros, concordância entre
solvers e testes independentes sustentam a portabilidade, mas não substituem uma
comparação futura com um ambiente DOLFIN de referência. Os hashes dos arquivos
originais estão em `test/original_sha256.json`.

Por fidelidade, não foram alteradas limitações científicas do algoritmo antigo:
para formas não simétricas (shallow water/Biot), seleção de autovalores reais não
é uma formulação por valores singulares da constante inf-sup. Também foram
mantidas a heurística de estabilidade e a omissão de combinações inválidas na
fábrica de espaços. Um demo informar “Unstable” não é falha de execução.

Para regenerar referências após uma alteração deliberadamente revisada:

```bash
bash run.sh test/generate_reference.py
```

Nunca trate a regeneração de referências como prova de correção de uma mudança.

## Ambiente validado

Python 3.11.15; Firedrake 2025.10.3; petsc4py/PETSc 3.24.5;
slepc4py/SLEPc 3.24.3; NumPy 2.4.4; SciPy 1.17.1; execução serial.

Fontes de compatibilidade:
- https://www.firedrakeproject.org/petsc-interface.html
- https://olddocs.fenicsproject.org/dolfin/2016.2.0/python/programmers-reference/cpp/mesh/UnitSquareMesh.html
- https://slepc.upv.es/release/documentation/manual/eps.html
