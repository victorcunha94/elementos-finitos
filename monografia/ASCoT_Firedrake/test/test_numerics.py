"""Numerical contracts, independent of console formatting (serial execution)."""
import ast
import pathlib
import unittest
import numpy as np
import scipy.linalg
from firedrake import *
from ascot import *
from ascot.eigenvalues import EigenProblem
from ascot.infsup import InfSupConstant
from ascot.mesh import hmax

ROOT = pathlib.Path(__file__).resolve().parents[1]


def definitions(name):
    tree = ast.parse((ROOT / 'demo' / name).read_text())
    # Load only imports and functions: never alter or execute demo mesh sweeps.
    tree.body = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef))]
    scope = {}
    exec(compile(tree, str(ROOT / 'demo' / name), 'exec'), scope)
    return scope


class NumericalTests(unittest.TestCase):
    def setUp(self):
        self.mesh = UnitSquareMesh(2, 2, diagonal='right')
        self.only = ascot_parameters['only_stable']
        self.cont = ascot_parameters['check_continuity']
        ascot_parameters['only_stable'] = False
        ascot_parameters['check_continuity'] = False

    def tearDown(self):
        ascot_parameters['only_stable'] = self.only
        ascot_parameters['check_continuity'] = self.cont

    def compare(self, a, b, bc=None, params=None):
        params = params or ascot_parameters['babuska']
        problem = EigenProblem(a, b, params, bc)
        got = np.asarray(problem.solve(1))
        A, B = problem.matrices()
        Ad, Bd = A.convert('dense'), B.convert('dense')
        aa, bb = Ad.getDenseArray().copy(), Bd.getDenseArray().copy()
        ref, vectors = scipy.linalg.eig(aa, bb)
        for i, ev in enumerate(ref):
            if np.isfinite(ev):
                v = vectors[:, i]
                residual = np.linalg.norm(aa @ v - ev * (bb @ v))
                scale = (np.linalg.norm(aa) + abs(ev)*np.linalg.norm(bb))*np.linalg.norm(v)
                self.assertLess(residual/max(scale, 1e-30), 1e-10)
        finite_ref = ref[np.isfinite(ref) & (abs(ref) < ascot_parameters['inf'])]
        for ev in got[np.isfinite(got) & (abs(got) < ascot_parameters['inf'])]:
            # The legacy full-spectrum path accepts imaginary parts below .1.
            self.assertLess(np.min(abs(finite_ref.real-ev)), 2e-7)
        real_ref = finite_ref[abs(finite_ref.imag) < .001].real
        target = params.get('spectral_shift', 0.)
        nearest = real_ref[np.argmin(abs(real_ref-target))]
        self.assertLess(np.min(abs(got-nearest)), 2e-7)
        for mat in [Ad, Bd, A, B]: mat.destroy()

    def test_poisson(self):
        d = definitions('poisson.py')
        V = FunctionSpace(self.mesh, 'DG', 1)
        u, v = TrialFunction(V), TestFunction(V)
        self.compare(d['_a'](v,u), d['H1_dg'](v,u))
        self.compare(d['H1_dg'](v,u), d['_a'](v,u))

    def test_mixed_and_stokes(self):
        for family, degree in [('CG',1), ('RT',1)]:
            V = VectorFunctionSpace(self.mesh,family,degree) if family=='CG' else FunctionSpace(self.mesh,family,degree)
            for qfamily in ['CG','DG']:
                Q = FunctionSpace(self.mesh,qfamily,1 if qfamily=='CG' else 0)
                W = V*Q
                u,p = TrialFunctions(W); v,q = TestFunctions(W)
                mass = (inner(u,v)+div(u)*div(v))*dx
                coupling = (div(v)*p+div(u)*q)*dx
                self.compare(mass+coupling, -p*q*dx, params=ascot_parameters['brezzi_infsup'])
        # Coercivity is exercised on a stable RT/DG pair, unlike mixedlaplace demo.
        W = FunctionSpace(self.mesh,'RT',1)*FunctionSpace(self.mesh,'DG',0)
        result = test_stability((lambda u,v: inner(u,v)*dx, lambda v,q: div(v)*q*dx),create_inner_products(['Hdiv','L2']),[W])
        self.assertTrue(result.is_stable())
        self.assertAlmostEqual(float(result.conditions[1].constants[0]), 1., places=8)

    def test_hodge(self):
        d=definitions('hodgelaplace.py')
        W=FunctionSpace(self.mesh,'CG',2)*FunctionSpace(self.mesh,'N1curl',2)
        bcs=[DirichletBC(W.sub(0),0,'on_boundary'),DirichletBC(W.sub(1),(0,0),'on_boundary')]
        u,v=TrialFunctions(W),TestFunctions(W)
        self.compare(d['a'](v,u),d['m'](v,u),bcs)

    def test_shallowwater(self):
        d=definitions('shallowwater.py')
        W=FunctionSpace(self.mesh,'RT',1)*FunctionSpace(self.mesh,'DG',0)
        u,v=TrialFunctions(W),TestFunctions(W)
        self.compare(d['c'](v,u),d['m'](v,u))

    def test_biot(self):
        d=definitions('biot-three-field.py')
        W=MixedFunctionSpace([VectorFunctionSpace(self.mesh,'CG',2),FunctionSpace(self.mesh,'DG',0),FunctionSpace(self.mesh,'RT',1)])
        u,v=TrialFunctions(W),TestFunctions(W)
        for epsilon in [1.,1e-2,1e-4,1e-6,0.]:
            with self.subTest(epsilon=epsilon):
                a,m=d['biot_three_field'](epsilon)
                self.compare(a(v,u),m(v,u))

    def test_reissner(self):
        d=definitions('reissnermindlin.py')
        tree=ast.parse((ROOT/'demo/reissnermindlin.py').read_text())
        for node in tree.body:
            if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ['TRIA0220','TRIA1B20','MINI1','MINI2'] for t in node.targets):
                exec(compile(ast.Module(body=[node],type_ignores=[]),'<families>','exec'),d)
        for name in ['TRIA0220','TRIA1B20','MINI1','MINI2']:
            with self.subTest(family=name):
                W=MixedFunctionSpace(d[name](self.mesh)); u,v=TrialFunctions(W),TestFunctions(W)
                bcs=[DirichletBC(W.sub(0),(0,0),'on_boundary'),DirichletBC(W.sub(1),0,'on_boundary')]
                a,m=d['reissner_mindlin'](.001)
                self.compare(a(v,u),m(v,u),bcs)

    def test_independent_p1_assembly(self):
        # Assemble CG1-vector/CG1 by elementary triangle formulas, without UFL,
        # Firedrake assembly or its DOF ordering. This checks the discretization
        # itself, not just two solvers operating on the same matrices.
        n = 2
        points = np.array([(i/n,j/n) for j in range(n+1) for i in range(n+1)])
        nv = len(points)
        mass = np.zeros((nv,nv)); divmass = np.zeros((2*nv,2*nv))
        coupling = np.zeros((nv,2*nv))
        for j in range(n):
            for i in range(n):
                bl=j*(n+1)+i; br=bl+1; tl=bl+n+1; tr=tl+1
                for ids in ([bl,br,tr],[bl,tr,tl]):
                    vertices=points[ids]
                    affine=np.column_stack([np.ones(3),vertices])
                    area=abs(np.linalg.det(affine))/2
                    gradients=np.linalg.inv(affine)[1:,:]
                    mass[np.ix_(ids,ids)] += area/12*(np.ones((3,3))+np.eye(3))
                    dofs=np.array(ids+ [v+nv for v in ids])
                    divergence=gradients.reshape(-1)
                    divmass[np.ix_(dofs,dofs)] += area*np.outer(divergence,divergence)
                    coupling[np.ix_(ids,dofs)] += area/3*np.tile(divergence,(3,1))
        Vmass=scipy.linalg.block_diag(mass,mass)+divmass
        a=np.block([[Vmass,coupling.T],[coupling,np.zeros_like(mass)]])
        b=scipy.linalg.block_diag(np.zeros_like(Vmass),-mass)
        ref=scipy.linalg.eigvals(a,b)
        ref=np.sort(ref[np.isfinite(ref)&(abs(ref)<1e10)].real)
        W=VectorFunctionSpace(self.mesh,'CG',1)*FunctionSpace(self.mesh,'CG',1)
        u,p=TrialFunctions(W); v,q=TestFunctions(W)
        problem=EigenProblem((inner(u,v)+div(u)*div(v)+div(v)*p+div(u)*q)*dx,-p*q*dx)
        A,B=problem.matrices()
        got=problem._dense(A,B)
        got=np.sort(got[np.isfinite(got)&(abs(got)<1e10)].real)
        np.testing.assert_allclose(got,ref,rtol=1e-10,atol=1e-12)
        A.destroy(); B.destroy()

    def test_legacy_postprocessing(self):
        c=InfSupConstant(.5, [0.,1.,4.,float('inf'),float('nan')])
        self.assertEqual(float(c),0.); self.assertEqual(c.singularities(),1)
        self.assertEqual(c.reduced_constant(),1.)
        c=InfSupConstant(.5, [1.,4.],operator=np.sqrt)
        np.testing.assert_allclose(c.values,[1.,2.])
        self.assertAlmostEqual(hmax(self.mesh),np.sqrt(2)/2)


if __name__=='__main__':
    unittest.main(verbosity=2)
