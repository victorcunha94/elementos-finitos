"""Firedrake/SLEPc backend for the original ASCoT spectral algorithm.

The legacy real-eigenvalue selection (including its two imaginary-part
thresholds) is deliberately retained; this is not a singular-value reformulation.
"""
__author__ = "Marie E. Rognes (meg@simula.no)"
__license__ = "GNU LGPL version 3 or any later version"

from firedrake import assemble, info
from slepc4py import SLEPc
from ascot.parameters import ascot_parameters


class EigenProblem:
    """Solve A x = lambda B x, with B = I when omitted."""

    def __init__(self, a, b=None, parameters=None, bc=None):
        self.a, self.b, self.parameters, self.bc = a, b, parameters, bc

    def matrices(self):
        # Unit diagonals in BOTH matrices preserve the legacy boundary
        # eigenvalues lambda=1. Firedrake also eliminates boundary columns;
        # for homogeneous conditions this leaves the same free-DOF pencil.
        bcs = self.bc or []
        if not isinstance(bcs, (list, tuple)):
            bcs = [bcs]
        A = assemble(self.a, bcs=bcs, mat_type="aij").petscmat
        B = assemble(self.b, bcs=bcs, mat_type="aij").petscmat if self.b is not None else None
        return A, B

    @staticmethod
    def _dense(A, B):
        """LAPACK QZ handles singular B and returns infinite eigenvalues."""
        import scipy.linalg
        if A.comm.size != 1:
            raise RuntimeError("Full-spectrum LAPACK currently requires a single MPI rank")
        a = A.convert("dense")
        b = B.convert("dense") if B is not None else None
        try:
            return scipy.linalg.eigvals(a.getDenseArray(), b.getDenseArray() if b is not None else None)
        finally:
            a.destroy()
            if b is not None:
                b.destroy()

    def solve(self, n=None):
        A, B = self.matrices()
        size = A.getSize()[0]
        n = size if n is None else n
        params = self.parameters or {}
        shift = params.get("spectral_shift", 0.0)
        eps = None
        try:
            if params.get("solver") == "lapack" or n >= size:
                values = self._dense(A, B)
            else:
                eps = SLEPc.EPS().create(comm=A.comm)
                eps.setOperators(A, B)
                eps.setProblemType(SLEPc.EPS.ProblemType.GNHEP if B is not None else SLEPc.EPS.ProblemType.NHEP)
                eps.setType("krylovschur")
                eps.setDimensions(n)
                eps.setTarget(shift)
                eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
                st = eps.getST()
                st.setType(SLEPc.ST.Type.SINVERT)
                ksp = st.getKSP()
                ksp.setType("preonly")
                ksp.getPC().setType("lu")
                ksp.getPC().setFactorSolverType("mumps")
                eps.setTolerances(1e-10, 10000)
                eps.solve()
                if eps.getConverged() < n or eps.getConvergedReason() < 0:
                    raise RuntimeError(f"SLEPc failed: reason={eps.getConvergedReason()}, converged={eps.getConverged()}")
                values = [eps.getEigenvalue(i) for i in range(eps.getConverged())]
            values = sorted(values, key=lambda x: abs(x-shift))
            eigenvalues = [float(v.real) for v in values if abs(v.imag) < 0.001]
            if not eigenvalues:
                raise RuntimeError("No real-valued eigenvalues found")
            if n < size and abs(eigenvalues[0]) < ascot_parameters["eps"] and not ascot_parameters["only_stable"]:
                info("Only zero eigenvalues detected. Computing all.")
                values = self._dense(A, B)
                eigenvalues = [float(v.real) for v in values if abs(v.imag) < 0.1]
            return eigenvalues
        finally:
            if eps is not None:
                eps.destroy()
            A.destroy()
            if B is not None:
                B.destroy()
