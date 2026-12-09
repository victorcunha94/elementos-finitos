# Reprodução ilustrativa da Figura 36.1 de Rognes

Executar `bash run.sh demo/solucao_darcy_rognes.py` no ambiente Firedrake.
A figura mostra soluções físicas, não autovetores. As constantes continuam
calculadas pelo ASCoT nos outros demos. Este script importa as mesmas formas
a e b e resolve a carga manufaturada por Firedrake/MUMPS.

Fonte: Rognes, capítulo 36, Figura 36.1, PDF local Simula.simula.962, página
669 (impressa 657). O capítulo começa na página 667 do PDF.
No livro sigma=grad(u_livro), f=-2*pi²*sin(pi*x)*sin(pi*y).
Aqui p=u_livro e velocidade=-sigma, portanto g=+2*pi²*p.
Pressão natural zero em toda a fronteira; sem BC essencial na velocidade.

Comparamos CG1-DG0 e RT1-DG0 em N=8,16,32. A figura vertical usa N=16,
sem suavização de DG0 e com limites comuns, incluindo os excessos de pressão.
Não é cópia pixel a pixel: inclui eixos, escala e uma paleta diferente.
Execução validada: resultados_analise/figura_36_1_fdpx2cn1.
Seis soluções; discrepância de conservação discreta <9e-13.
Erros L2 de pressão RT1-DG0: 0.065174, 0.032690, 0.016358.
Erros L2 de pressão CG1-DG0: 0.409233, 0.832837, 1.676432.

Montagem AIJ explícita e reserva de memória MUMPS icntl_14=100: a configuração
inicial falhou no caso CG1-DG0 N=32. A execução final concluiu os seis casos.
As saídas incompletas anteriores não são usadas no relatório.
