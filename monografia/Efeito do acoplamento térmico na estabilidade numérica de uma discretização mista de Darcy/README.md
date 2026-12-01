# Efeito do acoplamento térmico na estabilidade numérica de uma discretização mista de Darcy

Comece por **GUIA_DE_ESTUDO.md**: introdução, objetivos, equações, metodologia,
perguntas, cronograma e roteiro de leitura do código.

```bash
conda activate firedrake
export OMP_NUM_THREADS=1
python demo/referencia_linear.py
python test/verificar_referencia.py
```

- `demo/referencia_linear.py`: Darcy linear e transporte térmico conservativo.
- `test/verificar_referencia.py`: comparação independente com volumes finitos 1D.
- `VALIDACAO.md`: evidência da execução no ambiente local.
- `resultados/`: pastas novas criadas automaticamente a cada execução, com CSVs.

Use `python demo/referencia_linear.py --help` para parâmetros de malha e tempo.
Nesta etapa ainda não se calculam constantes inf-sup nem se resolve o caso não linear.
