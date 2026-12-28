"""Functional and conservation regressions. python -B -m unittest -v test_ice_front.py"""
import unittest, math
from ice_front import *
from dynamics import slab,examples

class Constitutive(unittest.TestCase):
    def test_signed_and_inverse_depth(self):
        for d in (1e-5,4e-4):
            self.assertAlmostEqual(steady_flux(1e-3,3e-4,.05,d),-steady_flux(3e-4,1e-3,.05,d))
            self.assertAlmostEqual(steady_flux(1e-3,0,.1,d),.5*steady_flux(1e-3,0,.05,d))
        self.assertEqual(steady_flux(.001,.001,.1,.001),0)
        self.assertEqual(steady_flux(.001,0,.1,0),0)
        self.assertEqual(steady_flux(.001,0,.1,.001,math.inf),0)
    def test_harmonic_mixture_and_limits(self):
        d,k=.0005,.001
        self.assertAlmostEqual(effective_D(260,600,d,k),1/(1/d+1/k))
        self.assertAlmostEqual(effective_D(260,1200,d,math.inf),d/2)
        self.assertAlmostEqual(effective_D(260,1200,math.inf,k),k)
        self.assertAlmostEqual(effective_D(260,600,d,k,porosity=.5,tortuosity=2),.25/(1/d+1/k))
        self.assertEqual(capillary_D(260,600,0,.4,2.),0)
        with self.assertRaises(ValueError):ps_ice(273.6)
    def test_finite_ice_quasi(self):
        x,m,L,q=quasi_step(.01,1e5,ice=.001,capacity=1,L=.1,D=.001,rho_frozen_bulk=300)
        self.assertEqual(x,.001);self.assertEqual(m,0);self.assertAlmostEqual(q,L_SUB*x)
        self.assertAlmostEqual(L,.1+.001/300)
        x,m,L,q=quasi_step(-.01,1e5,ice=.998,capacity=1,L=.1,D=.001,rho_frozen_bulk=300)
        self.assertAlmostEqual(x,-.002);self.assertEqual(m,1);self.assertAlmostEqual(q,-L_SUB*.002)
        kw=dict(ice=0.,capacity=1,L=.1,D=.001)
        self.assertEqual(quasi_step(-.01,100.,**kw)[0],0)
        self.assertLess(quasi_step(-.01,100.,seed_empty=True,**kw)[0],0)
    def test_forward_reverse_pore_lag_and_heat_budget(self):
        for d in [None,315.]:
            a=quasi_step(.0001,1500.,ice=.1,capacity=1.,L=.05,D=.0003,rho_frozen_bulk=d)
            b=quasi_step(-.0001,1500.,ice=a[1],capacity=1.,L=a[2],D=.0003,rho_frozen_bulk=d)
            self.assertAlmostEqual(a[0]+b[0],0,places=14);self.assertAlmostEqual(b[2],.05)
            self.assertEqual(quasi_step(.01,1.,ice=.1,capacity=1.,L=.05,D=.0003,heat_in=0)[0],0.)
        x,_,_,q=quasi_step(.01,10000.,ice=10,capacity=10,L=.1,D=.0001,heat_in=5.)
        self.assertAlmostEqual(q,5);self.assertAlmostEqual(x,5/L_SUB)
    def test_retreat_semigroup(self):
        kw=dict(ice=.8,capacity=1,L=.05,D=.00034,rho_frozen_bulk=200)
        a=quasi_step(.0003,20000.,**kw)
        y=0.
        for _ in range(20):
            b=quasi_step(.0003,1000.,**kw);kw.update(ice=b[1],L=b[2]);y+=b[0]
        self.assertAlmostEqual(a[0],y,14);self.assertAlmostEqual(a[2],kw['L'],14)

class Storage(unittest.TestCase):
    def base(self,**change):
        c=dict(m=.01,cap=.03,L=.05,D=.0004,phi=.4,T=220.,H=None,air_rho=0.,rho=[0.]*12)
        c.update(change);return Column(**c)
    def test_closed_equal_gradient(self):
        s=p_to_rho(ps_ice(220),220)
        c=self.base(rho=[s]*13,air_rho=s,H=1)
        m0=c.inventory()
        for _ in range(16):c.step(.3)
        self.assertLess(abs(c.heat),1e-10);self.assertLess(abs(c.inventory()-m0),1e-14)
    def test_sealed_bed(self):
        c=self.base(D=0);m0=c.inventory();c.step(123)
        self.assertEqual((c.out,c.heat,c.inventory()),(0,0,m0))
    def test_sealed_top_is_not_sealed_bed(self):
        c=self.base(r_ext=math.inf)
        m0=c.inventory();c.step(10)
        self.assertGreater(c.positive,0);self.assertEqual(c.out,0)
        self.assertAlmostEqual(c.inventory(),m0,14)
    def test_empty_ice_and_no_vapor(self):
        c=self.base(m=0);c.step(1000)
        self.assertEqual(c.inventory(),0);self.assertEqual(c.out,0)
    def test_no_seed_vs_seed(self):
        a,b=[self.base(m=0,air_rho=.0001,rho=[.0001]*12,H=.1,seed_empty=h) for h in (False,True)]
        a.step(1);m0=b.inventory();b.step(1)
        self.assertEqual(a.m,0);self.assertGreater(b.m,0);self.assertLess(b.heat,0);self.assertAlmostEqual(b.inventory(),m0,14)
    def test_signed_deposition_and_flip(self):
        c=self.base(air_rho=.0001,rho=[.0001]*12);m0=c.inventory()
        h=c.step(60);self.assertLess(h['front_kg_m2'],0);self.assertLess(h['upper_kg_m2'],0)
        self.assertAlmostEqual(h['heat_J_m2']/L_SUB,h['front_kg_m2'])
        c.air_rho=0;c.step(.5);self.assertGreater(c.step(1000)['front_kg_m2'],0);self.assertAlmostEqual(m0,c.inventory(),13)
    def test_capped_deposition_captures_finite_receiver_gas_once(self):
        c=self.base(m=.00999999,cap=.01,H=.0001,rho=[.0001]*12,air_rho=.0001)
        m0=c.inventory();c.step(10)
        self.assertAlmostEqual(c.m,.01,14);self.assertAlmostEqual(c.inventory(),m0,14);self.assertLess(c.heat,0)
        self.assertLessEqual(c.deposited,m0)
        h=c.step(1);self.assertAlmostEqual(h['front_kg_m2'],0,15)
    def test_ice_exhaustion_and_no_recharge(self):
        c=self.base(m=1e-10,cap=1.)
        initial=c.m;h=c.step(100);self.assertEqual(c.m,0.);self.assertAlmostEqual(h['front_kg_m2'],initial,15)
        self.assertEqual(c.step(200)['front_kg_m2'],0.);self.assertLessEqual(c.out,initial+1e-16)
        self.assertAlmostEqual(c.inventory(),initial,15)
    def test_separate_latent_budgets_and_inventory(self):
        c=self.base();m0=c.inventory()
        h=c.step(10,heat_in=.002);self.assertAlmostEqual(h['heat_J_m2'],.002,13)
        self.assertAlmostEqual(c.inventory(),m0,14)
        old=c.m;c.air_rho=.0001
        c.step(10,heat_sink=0);self.assertEqual(old,c.m)
        h=c.step(10,heat_sink=.001);self.assertAlmostEqual(h['heat_J_m2'],-.001,13)
        self.assertAlmostEqual(c.inventory(),m0,14)
    def test_closed_vs_open_and_prestored_vapor(self):
        a=examples();v=a['boundary_cases']
        z=v['zero_heat_old_pore_gas'];self.assertGreater(z['prescribed_boundary_net_out_kg_m2'],0.);self.assertEqual(z['subl_kg_m2'],0)
        self.assertLess(v['finite_1m_receiver']['subl_kg_m2'],v['open_thermostat']['subl_kg_m2']*.1)
        self.assertAlmostEqual(v['finite_1m_receiver']['subl_kg_m2'],a['finite_receiver_equilibrium_water_kg_m2'],12)
        self.assertEqual(v['zero_heat_dry']['subl_kg_m2'],0.)
        for t in v.values():
            self.assertLess(abs(t['mass_residual_kg_m2']),1e-13)
            self.assertLess(abs(t['latent_residual_J_m2']),1e-7)
        b=a['retreat_geometry_test']
        self.assertLess(b['initially_ice_cemented_regolith']['lost_kg_m2'],b['fixed_screen_opening_separate_gap']['lost_kg_m2'])
        self.assertLess(b['fixed_screen_opening_separate_gap']['lost_kg_m2'],b['following_screen']['lost_kg_m2'])
    def test_independent_space_and_time_refinement(self):
        # One refinement axis at a time; true cumulative difference to analytic series from t=0.
        for opts in ([[8,1024],[16,1024],[32,1024]],[[100,16],[100,64],[100,256]]):
            q=[abs(slab(n,k)['upper_relative_error']) for n,k in opts]
            self.assertGreater(q[0],q[1]);self.assertGreater(q[1],q[2])
        self.assertLess(abs(slab(32,256)['upper_relative_error']),.006)
if __name__=='__main__':unittest.main()
