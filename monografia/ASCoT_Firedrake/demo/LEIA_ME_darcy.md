# Darcy enxuto: condições de Brezzi com ASCoT

```bash
conda activate firedrake
bash run.sh demo/darcy.py
```

O demo combina a geração de famílias de `stokes.py` com a chamada de
`mixedlaplace.py`:

```python
a = lambda u, v: inner(u, v)*dx
b = lambda v, q: div(v)*q*dx
result = test_stability((a, b), W, W_hs)
```

A forma a representa Darcy com viscosidade e permeabilidade unitárias.
W contém os produtos internos H(div) e L2 produzidos pelo ASCoT. Não há
cálculo direto com SciPy ou implementação própria do problema espectral.

O ASCoT calcula beta_h e, quando não há núcleo de pressão detectado, alpha_h
(coercividade no núcleo discreto de b). Quando há singularidade em beta_h,
o próprio test_stability omite alpha_h; isso aparece como coleção vazia.
O programa imprime as condições, seus valores, taxas e a classificação,
além da lista final dos pares aprovados pelo critério de Brezzi do ASCoT.
Não calcula a constante global gamma_h nem resolve a solução física.

Preserva quadrado unitário, N=2,4,6,8, diagonal right, graus i=1,...,4 e
j=0,...,i-1, ausência de BC essencial e parâmetros padrão do demo anterior.
A fábrica inclui CG vetorial, RT e BDM para Hdiv, e CG/DG para L2.
A classificação é numérica e heurística; não é uma prova assintótica.

Este é um experimento mínimo distinto do relatório (retângulo físico,
contornos mistos e cinco malhas). A escolha j<i inclui Taylor-Hood CG2/CG1,
mas não os controles CG1/CG1 e RT1/DG1. Não foi alterada nesta adaptação.

O núcleo ASCoT e as referências de regressão permanecem intactos. O demo
é executado separadamente da suíte com referências históricas.

Execução completa das duas condições concluída: 11 pares aprovados pelo ASCoT.
A saída em VALIDACAO_darcy.txt substitui a validação antiga somente de inf-sup.
O bloco de execução agora está protegido por `if __name__ == "__main__"`:
o comparativo importa exatamente as mesmas formas, espaços, malhas e normas,
sem executar a varredura duas vezes.
