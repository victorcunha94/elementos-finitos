import numpy as np
import numpy.linalg as la

#OS PONTOS DE INTEGRAÇÃO QUADRATURA NEM SEMPRE COINCIDEM COM OS NÓS DO ELEMENTO
#O JACOBIANO É A DERIVADA DA TRANSFORMAÇÃO AFIM

def ponto_medio(f, a, b, n):
    h = (b - a) / n
    soma = sum(f(a + (i + 0.5) * h) for i in range(n))
    return soma * h

def map_linear(x, e_fisico):
    """Essa função faz a transformação elemento físico -> elemento mestre"""
    e_afim = [0, 1]
    xi = e_afim[0] + ((e_afim[1] - e_afim[0]) / (e_fisico[1] - e_fisico[0]) )*(x - e_fisico[0])
    return xi

xi = map_linear(1,[-1, 2])
print(xi)

def F_K(xi, e_fisico):
    """ elemento mestre -> elemento físico """
    e_afim = [0, 1]
    x = e_fisico[0] + (e_fisico[1] - e_fisico[0]) / (e_afim[1] - e_afim[0])*(xi - e_afim[0])
    return x

x = F_K(xi,[-1, 2])
print(x)



