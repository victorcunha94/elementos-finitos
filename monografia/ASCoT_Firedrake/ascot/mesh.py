"""Mesh-size compatibility with DOLFIN's maximum cell diameter."""
from firedrake import Function, FunctionSpace, CellDiameter
from mpi4py import MPI

def hmax(mesh):
    diameters = Function(FunctionSpace(mesh, "DG", 0)).interpolate(CellDiameter(mesh))
    local = max(diameters.dat.data_ro, default=0.0)
    return mesh.comm.allreduce(float(local), op=MPI.MAX)
