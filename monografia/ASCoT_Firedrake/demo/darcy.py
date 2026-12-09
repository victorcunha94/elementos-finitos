# Adaptado dos demos stokes.py e mixedlaplace.py de Marie E. Rognes (meg@simula.no).
__license__ = "GNU LGPL version 3 or any later version"

from firedrake import *
from ascot import *

set_log_level(WARNING)

# Darcy com mu=K=1: massa da velocidade e acoplamento pela divergência.
a = lambda u, v: inner(u, v)*dx
b = lambda v, q: div(v)*q*dx

# Mesmo domínio e sequência de malhas do demo stokes.py, sem BC essencial.
meshsizes = list(range(2, 10, 2))
meshes = [UnitSquareMesh(n, n, diagonal="right") for n in meshsizes]

# Hdiv inclui CG vetorial, RT e BDM; L2 inclui CG e DG.
specifications = {"value_dimensions": (2, 1),
                  "degrees": [(i, j) for i in range(1, 5) for j in range(i)],
                  "spaces": ("Hdiv", "L2")}
spaces = create_spaces(meshes, **specifications)
W = create_inner_products(specifications["spaces"])

ascot_parameters["only_stable"] = True

if __name__ == "__main__":
    stable_elements = []
    for W_hs in spaces:
        result = test_stability((a, b), W, W_hs)
        print(W_hs[0].ufl_element().shortstr(), flush=True)
        print(result, flush=True)
        for condition in result.conditions:
            print(condition, flush=True)
        if result.is_stable():
            stable_elements += [W_hs[0].ufl_element()]
    
    print()
    print("Number of elements passing the Darcy Brezzi tests: %d" % len(stable_elements))
    print("These are:")
    for element in stable_elements:
        print(element.shortstr())
