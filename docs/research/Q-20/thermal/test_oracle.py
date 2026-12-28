import json, math, sys, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT)); import oracle as o
class ThermalOracle(unittest.TestCase):
    def test_reference_units(self):
        self.assertAlmostEqual(o.pice(240),27.272,delta=.003) # Murphy–Koop Table C1
        self.assertAlmostEqual(o.dm(260,600)*1e4,26.4,delta=.7) # H07 §90, independent check on units
        self.assertGreater(o.rhoice(250),o.rhoice(245))
        with self.assertRaises(ValueError):o.pice(280.)
    def test_geometry_and_scales(self):
        for r in (1e-8,1e-6,1e-4):
            D=o.transport(250,600,r); self.assertGreater(D,0.); self.assertLess(D,min(o.dm(250,600),o.dk(250,r)))
            self.assertLess(o.transport(250,1200,r),D);self.assertAlmostEqual(o.transport(250,600,r,.21),D/2)
        self.assertEqual(o.transport(250,600,0.),0.);self.assertEqual(o.transport(250,600,1e-5,0.),0.)
        r=o.cap_identification(); vals=r['rows'];self.assertTrue(all(abs(v['Dbulk_m2_s_at_250K']['600']-.0004)<1e-15 for v in vals));self.assertGreater(vals[0]['Dbulk_m2_s_at_250K']['20000']/vals[-1]['Dbulk_m2_s_at_250K']['20000'],2.)
    def test_stefan_not_a_mass_fraction(self):
        for x,y in ((.41,.03),(.01,.01),(.100000001,.1)):
            G=o.concentration_factor(x,y);self.assertGreater(G,1.);self.assertAlmostEqual(G,o.concentration_factor(y,x));self.assertLessEqual(G,1/(1-max(x,y))+1e-12);self.assertGreaterEqual(G,1/(1-min(x,y))-1e-12)
        with self.assertRaises(ValueError):o.concentration_factor(1.,.3)
    def test_slab_analytic_limits_and_signed_storage(self):
        a=o.slab_series(.05); b=o.slab_series(5);self.assertGreater(a['M_in'],a['M_out']);self.assertAlmostEqual(b['M_stored'],.5);self.assertAlmostEqual(b['M_out'],5-1/6);self.assertAlmostEqual(b['M_in'],5+1/3)
        # Reverse by one unit from uniform positive background so no negative density is required.
        f,r=o.slab_fv(30,.15,1,1.),o.slab_fv(30,.15,-1,1.); self.assertGreaterEqual(r['min_c'],0.)
        for k in ('flux_in','flux_out','M_in','M_out','M_stored'): self.assertAlmostEqual(f[k],-r[k],delta=1e-13)
        self.assertLess(abs(f['mass_residual']),1e-12);self.assertLess(abs(r['mass_residual']),1e-12)
    def test_dry_slab_grid(self):
        for a in o.transient_outputs()['rows']:
            q=a['grids'];self.assertLess(q[-1]['max_flux_error'],4e-4);self.assertLess(q[-1]['max_mass_error'],5e-5)
            self.assertTrue(all(b['max_flux_error']<a['max_flux_error'] for a,b in zip(q,q[1:])));self.assertTrue(all(abs(a['mass_residual'])<1e-11 for a in q))
    def test_retreat_and_drivers(self):
        a=o.front_mass(1000,.003,100.,14.,100.);v=a['transferred_kg_m2'];self.assertAlmostEqual(100*v+7*v*v,3.)
        self.assertEqual(o.front_mass(1000,.003,100.,0.,100.,energy_j=0.)['transferred_kg_m2'],0.)
        self.assertEqual(o.front_mass(1000,.003,100.,0.,0.)['transferred_kg_m2'],0.)
        b=o.geometry_output();v=[b['rows'][k]['transferred_kg_m2'] for k in ('settling_or_fixed_L','static_cover_free_gap','dry_matrix_at_front_Si_1','dry_matrix_at_front_Si_0.25')];self.assertEqual(v,sorted(v,reverse=True));self.assertAlmostEqual(b['energy_cap_one_day']['transferred_kg_m2']*o.LS,21600.)
    def test_closed_calorimeter_and_finite_donor(self):
        for kw,sgn in (({},1),({'ice0':.0005,'v0':.001,'t0':235.},-1),({'ice0':.0001},1),({'v0':o.rhoice(245.),'t0':245.},0)):
            a=o.closed_cell(**kw); self.assertGreaterEqual(a['min_ice_kg_m2'],0.); self.assertAlmostEqual(a['water_residual_kg_m2'],0.);self.assertLess(a['total_U_error_J_m2'],1e-8)
            self.assertAlmostEqual(a['vfinal_kg_m2'],a['analytic_eq_v_kg_m2'],delta=1e-12);self.assertAlmostEqual(a['Tfinal_K'],a['analytic_eq_T_K'],delta=1e-8)
            if sgn: self.assertGreater(a['signed_phase_mass_kg_m2']*sgn,0.);self.assertLess((a['Tfinal_K']-a['T0_K'])*sgn,0.)
            else:self.assertEqual(a['signed_phase_mass_kg_m2'],0.)
        a=o.closed_cell(ice0=.0001);self.assertEqual(a['icefinal_kg_m2'],0.);self.assertLess(a['RHice'],.2)
    def test_closed_dynamic_refinement(self):
        ref=o.closed_cell(duration=30,step=.03125)['vfinal_kg_m2'];err=[abs(o.closed_cell(duration=30,step=h)['vfinal_kg_m2']-ref) for h in (2,1,.5)]
        self.assertTrue(all(b<a*.28 for a,b in zip(err,err[1:])))
    def test_frost_boundaries_and_budget(self):
        f=o.frost_output();self.assertEqual(o.equilibrium_depth(4),0.);self.assertGreater(o.equilibrium_depth(.6),o.equilibrium_depth(1.6));self.assertLess(f['selected_six_hour_layer_mass']['empty_pore_vapour_at_1p6_g_m3_kg_m2'],f['selected_six_hour_layer_mass']['kg_m2']/1e4)
        for r in f['initial_tangent_demo'].values():self.assertLess(abs(r['column_balance_kg_m2_s']),1e-15);self.assertGreater(r['surface_flux_kg_m2_s'],r['plate_flux_kg_m2_s']);self.assertTrue(all(c['initial_deposition_kg_m2_s']>=0. for c in r['slices']))
        nominal=f['initial_tangent_demo']['1.6'];peak=max(nominal['slices'],key=lambda x:x['initial_deposition_kg_m2_s']);self.assertAlmostEqual(peak['z1_m'],.015);self.assertGreater(f['initial_tangent_demo']['3.2']['peak_5mm_6h_fill_linear'],3*nominal['peak_5mm_6h_fill_linear'])
    def test_saved_cross_checks(self):
        a=json.loads((ROOT/'cross-results.json').read_text());self.assertLess(a['common_D_relative_error'],1e-12)
        for r in a['series_comparisons']:
            lv=r['levels'];self.assertLess(lv[-1]['max_flux_abs'],.0033);self.assertLess(lv[-1]['max_mass_abs'],.00026);self.assertLess(abs(lv[-1]['inventory_error_kg_m2']),1e-14);self.assertGreater(lv[-1]['basal_abs_kg_m2'],lv[-1]['upper_abs_kg_m2']);self.assertTrue(all(b['max_flux_abs']<a['max_flux_abs'] for a,b in zip(lv,lv[1:])))
        self.assertAlmostEqual(a['closed_model_heat_limited']['heat_J_m2'],a['closed_model_heat_limited']['limit_J_m2']);self.assertAlmostEqual(a['sealed_error_kg_m2'],0.)
if __name__=='__main__':unittest.main()
