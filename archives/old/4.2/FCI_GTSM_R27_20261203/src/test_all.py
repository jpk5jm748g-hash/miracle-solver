#!/usr/bin/env python3
import sys,unittest,math
import numpy as np
from scipy.linalg import eigh
from ed_fci import onebody,fock_hamiltonian,band_chern,TX,TY,SZ,bitstates
from geometry import mobius_onebody,solid_torus_surface,left_halfspace_edge
from exact_matrix import build_zero_twist_exact
class MicroscopicTests(unittest.TestCase):
    def test_hermiticity_charge_and_single_particle(self):
        Lx,Ly=3,3;thx,thy,phi=.123,-.321,.67
        h=onebody(Lx,Ly,thx,thy,phi)
        self.assertLess(np.linalg.norm(h-h.conj().T),1e-12)
        H=fock_hamiltonian(Lx,Ly,1,0,0,thx,thy,phi)
        self.assertLess(np.linalg.norm(H.toarray()-h),1e-12)
        self.assertEqual(H.shape,(18,18))
    def test_charge_sector_dimension(self):
        H=fock_hamiltonian(3,3,3,2.,1.)
        self.assertEqual(H.shape,(816,816))
        self.assertLess(np.linalg.norm((H-H.getH()).toarray()),1e-12)
    def test_exact_band_gap_and_chern(self):
        for x in np.linspace(-np.pi,np.pi,11):
            for y in np.linspace(-np.pi,np.pi,11):
                val=np.sin(x)**2+np.sin(y)**2+(-1+np.cos(x)+np.cos(y))**2
                exact=1+2*(1-np.cos(x))*(1-np.cos(y))
                self.assertAlmostEqual(val,exact,places=12)
                self.assertGreater(val,1.-1e-12)
        self.assertLess(abs(band_chern()-1),1e-10)
    def test_phases_periodic(self):
        a=onebody(3,3,.3,.5,.7)
        for dx,dy,df in [(2*np.pi,0,0),(0,2*np.pi,0),(0,0,2*np.pi)]:
            b=onebody(3,3,.3+dx,.5+dy,.7+df)
            self.assertLess(np.linalg.norm(a-b),1e-12)
    def test_mobius_and_solid_torus(self):
        h=mobius_onebody(5,4,.17,phi=.21)
        self.assertEqual(h.shape,(40,40))
        self.assertLess(np.linalg.norm(h-h.conj().T),1e-12)
        xyz=solid_torus_surface(5,4)
        self.assertEqual(xyz.shape,(20,3))
    def test_exact_free_halfspace_edge(self):
        for k in [.0,.2,.5,.9]:
            energy,lam,res=left_halfspace_edge(k,40)
            self.assertAlmostEqual(energy,-np.sin(k))
            self.assertAlmostEqual(lam,1-np.cos(k))
            self.assertLess(res,1e-12)
    def test_dense_gap66(self):
        H=fock_hamiltonian(2,3,2,2.,1.).toarray()
        E=eigh(H,eigvals_only=True)
        self.assertLess(E[2],-3.377)
        self.assertGreater(E[3],-3.204)
        self.assertGreater(E[3]-E[2],.173)
    def test_exact_integer_matrix_identity(self):
        Ar,Bi=build_zero_twist_exact(2,3,2,2,1,-1)
        H=fock_hamiltonian(2,3,2,2.,1.).toarray()
        self.assertTrue(np.array_equal(2*H.real,np.array(Ar)))
        self.assertTrue(np.array_equal(2*H.imag,np.array(Bi)))
    def test_ground_multiplicity_3x3(self):
        H=fock_hamiltonian(3,3,3,2.,1.).toarray()
        E=eigh(H,eigvals_only=True,subset_by_index=(0,5),driver='evr')
        self.assertLess(E[3]-E[0],1e-10)
        self.assertGreater(E[4]-E[3],.93)
    def test_r02_exact_rational_gaussian_tail(self):
        from fractions import Fraction as F
        from certify_disorder_sharp import verify
        a=verify(12,2,F(1,200),F(1,100),F(50203,1000000),F(173,1000))
        b=verify(18,3,F(1,200),F(1,100),F(72312,1000000),F(93,100))
        self.assertEqual(a['ordered_disjoint_pairs'],2970)
        self.assertEqual(b['ordered_disjoint_pairs'],371280)
        self.assertEqual(a['lower_gap_strictly_greater_than'],'122797/1000000')
        self.assertEqual(b['lower_gap_strictly_greater_than'],'107211/125000')
    def test_r02_three_phase_flux_collar_norm(self):
        base=onebody(3,3,0,0,0)
        self.assertAlmostEqual(np.linalg.norm(TX,2),1.,places=12)
        self.assertAlmostEqual(np.linalg.norm(TY,2),1.,places=12)
        for vals in [(0.02,0.04,0.01),(0.0,0.0,0.10),(-0.03,0.02,0.02)]:
            h=onebody(3,3,*vals)
            self.assertLessEqual(np.linalg.norm(h-base,2),sum(abs(x) for x in vals)+1e-12)

if __name__=='__main__':unittest.main(verbosity=2)
