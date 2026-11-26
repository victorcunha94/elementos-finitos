# Validação do primeiro experimento

Executado no destino final com `conda activate firedrake`, `OMP_NUM_THREADS=1`
e `OPENBLAS_NUM_THREADS=1`, usando `python test/verificar_referencia.py`.

Ambiente: Firedrake 2025.10.3, Python 3.11.15; execução serial.

| N | Erro L2 de pressão | Maior resíduo térmico | Diferença máxima para FV 1D |
|---|---:|---:|---:|
| 4 | 7.216878e-2 | 1.695e-15 | 2.776e-15 |
| 8 | 3.608439e-2 | 6.314e-16 | 1.210e-14 |
| 16 | 1.804220e-2 | 5.412e-16 | 2.132e-14 |

Todas as execuções usam tempo final 0.5, dt=0.01, 50 passos e kappa=0.01.
Passaram as verificações de solução exata de Darcy, média celular da pressão,
divergência, erro de pressão previsto, temperatura finita entre 0 e 1 e balanço
global de energia. A referência independente monta o balanço 1D por célula
sem Firedrake/UFL. Essa comparação verifica o esquema discreto, não constitui
prova de convergência para a EDP térmica ou teste inf-sup do trio.

Os scripts e resultados anteriores de ASCoT/SPE10 não foram modificados.

## Log integral

```text
N=4; passos=50; dt=0.01; kappa=0.01
Erro L2 velocidade: 5.988e-16; norma L2 divergencia: 4.024e-15
Erro L2 pressao: 7.216878e-02; esperado h/sqrt(12): 7.216878e-02
Temperatura final: [0.159869, 0.869267]
Maior residuo do balanco: 1.695e-15
Resultados: /home/victorcunha/Documentos/repository/elementos-finitos/monografia/Efeito do acoplamento térmico na estabilidade numérica de uma discretização mista de Darcy/resultados/referencia_N4_1q3r96zj
PASS N=4: diferença máxima Firedrake/volumes finitos 1D = 2.776e-15
N=8; passos=50; dt=0.01; kappa=0.01
Erro L2 velocidade: 1.605e-15; norma L2 divergencia: 2.079e-14
Erro L2 pressao: 3.608439e-02; esperado h/sqrt(12): 3.608439e-02
Temperatura final: [0.0729328, 0.978806]
Maior residuo do balanco: 6.314e-16
Resultados: /home/victorcunha/Documentos/repository/elementos-finitos/monografia/Efeito do acoplamento térmico na estabilidade numérica de uma discretização mista de Darcy/resultados/referencia_N8_vyxh2xpu
PASS N=8: diferença máxima Firedrake/volumes finitos 1D = 1.210e-14
N=16; passos=50; dt=0.01; kappa=0.01
Erro L2 velocidade: 3.820e-15; norma L2 divergencia: 9.077e-14
Erro L2 pressao: 1.804220e-02; esperado h/sqrt(12): 1.804220e-02
Temperatura final: [0.0247766, 0.998312]
Maior residuo do balanco: 5.412e-16
Resultados: /home/victorcunha/Documentos/repository/elementos-finitos/monografia/Efeito do acoplamento térmico na estabilidade numérica de uma discretização mista de Darcy/resultados/referencia_N16_zmu5x1sq
PASS N=16: diferença máxima Firedrake/volumes finitos 1D = 2.132e-14
3/3 malhas verificadas
```
