import json,math,os,subprocess,tempfile,unittest
from pathlib import Path
from finite import parcel,partial,run
from geography import pq_index,pq_val,sw_value,sampleq
HERE=Path(__file__).resolve().parent
load=lambda p: json.loads((HERE/p).read_text())
V,G,F=map(load,['viii.json','geography.json','finite.json'])
class Finite(unittest.TestCase):
 def p(self,**change):
  args=dict(P=600,T=225,ice=8,v=0.,n=35,C=.6,limitT=251.95,D=1e-4,L=.05,seconds=86400);args.update(change);return parcel(**args)
 def test_mass_heat_replay(self):
  self.assertEqual(run(V),F)
  for s in F['rows']:
   for r in s['snapshots']:
    self.assertIsNone(r['adoptedSiteFlux_kg_m2_s'])
    if r['status']!='hypothetical transfer only':continue
    a=r['finite'];self.assertLess(a['adiabaticMassError_kg_m2'],1e-11);self.assertLess(a['adiabaticEnthalpyError_MJ_m2'],1e-12);self.assertLess(abs(a['terminal_pV_pIceResidual_Pa']),1e-7)
    for k in ['isothermalEquilibriumTransfer_kg_m2','noBoundaryHeatEquilibriumTransfer_kg_m2','isothermalTransferAfterInterval_kg_m2']:
     self.assertGreaterEqual(a[k],-r['referenceVapor_kg_m2']-1e-12);self.assertLessEqual(a[k],r['referenceIce_kg_m2']+1e-12)
 def test_seal_and_eventually_saturate(self):
  f='isothermalTransferAfterInterval_kg_m2'
  self.assertEqual(self.p(D=0)[f],0.);self.assertEqual(self.p(seconds=0)[f],0.)
  self.assertEqual(self.p(seconds=1e15)[f],self.p()['isothermalEquilibriumTransfer_kg_m2'])
 def test_zero_and_limited_stock(self):
  for initial in [0.,1e-9,1e-5]:
   self.assertAlmostEqual(self.p(ice=initial,seconds=1e16)['isothermalTransferAfterInterval_kg_m2'],initial,14)
 def test_supersaturated_receiver_deposits_with_finite_cap(self):
  f=self.p(v=.02,ice=0);self.assertGreater(f['noBoundaryHeatEquilibriumTransfer_kg_m2'],-.02)
  self.assertLess(f['noBoundaryHeatEquilibriumTransfer_kg_m2'],0);self.assertGreater(f['noBoundaryHeatFinal_T_K'],225)
 def test_independent_analytic_isothermal_equilibrium(self):
  f=self.p();p=f['initial_pIce_Pa']; end=35*.01801528*p/(600-p);self.assertAlmostEqual(end,f['isothermalEquilibriumTransfer_kg_m2'],14)
 def test_cooling_reduces_positive_transfer(self):
  f=self.p();self.assertLess(f['noBoundaryHeatEquilibriumTransfer_kg_m2'],f['isothermalEquilibriumTransfer_kg_m2']);self.assertLess(f['noBoundaryHeatFinal_T_K'],225)
 def test_resistance_and_semigroup(self):
  k='isothermalTransferAfterInterval_kg_m2';a=self.p(seconds=43200)[k];b=self.p(ice=8-a,v=a,seconds=43200)[k]
  self.assertAlmostEqual(a+b,self.p()[k],12)
  self.assertAlmostEqual(self.p(L=.1,D=2e-4)[k],self.p()[k],13)
  self.assertGreater(self.p(L=.02)[k],self.p(L=.2)[k])
 def test_domain_and_input(self):
  self.assertIsNone(self.p(T=260));self.assertIsNone(self.p(P=1))
  for param,val in [('C',0),('D',-1),('ice',-1),('seconds',-1),('L',0),('T',float('nan'))]:
   with self.assertRaises(ValueError):self.p(**{param:val})
 def test_sign_information_not_supported_at_age7(self):
  for r in F['rows']:
   b=next(s for s in r['snapshots'] if s['age']==7)['temperatureSensitivity_kg_m2'];self.assertLess(b['-3'],0);self.assertGreater(b['3'],0)
class Empirical(unittest.TestCase):
 def test_missing_is_not_zero(self):
  self.assertIsNone(sw_value(-3.402823e38,-3.402823e38));self.assertEqual(sw_value(0.,-3.402823e38),0);self.assertEqual(sw_value(-1.,-3.402823e38),-1)
  self.assertIsNone(pq_val(-32768,-32768)[1]);self.assertIsNone(pq_val(.8,100)[1]);self.assertEqual(pq_val(0.,150)[1],0.)
 def test_halfopen_and_dateline(self):
  self.assertEqual(pq_index(-42.4,70.5),(264,141));self.assertEqual(pq_index(-42.4,70.5-1e-7),(264,140));self.assertEqual(pq_index(18.4,-134),pq_index(18.4,226));self.assertEqual(pq_index(0,-180),pq_index(0,180))
 def test_site_proxies_and_no_direct_evidence(self):
  self.assertEqual([s['id'] for s in V['sites']],[s['id'] for s in G['rows']])
  for r in G['rows']:
   self.assertIsNone(r['pq19']['proxyDepthM']);self.assertEqual(r['pq19']['neighborSupportOf9'],0)
   self.assertTrue(all(v is None for v in r['siteTransfer'].values()))
   for m in r['SWIM2'].values():self.assertEqual(m['validOf9'],9);self.assertLessEqual(m['neighborRange'][0],m['score']);self.assertGreaterEqual(m['neighborRange'][1],m['score'])
 def test_known_actual_pressure_temperature_screen(self):
  self.assertEqual([s['screen']['bothIn'] for s in V['sites']],[0,0,483]);self.assertEqual([s['screen']['bothAndSolidOnly'] for s in V['sites']],[0,0,94])
  for s in V['sites']:
   for r in s['snapshots']:
    self.assertAlmostEqual(r['ice']+r['vapor']+r['liquid'],s['profile']['iceKgM2'],9)
 def test_phoenix_censoring(self):
  c=load('phoenix.json');self.assertEqual(c['lightIce']['n']+c['iceCement']['n'],c['allDetections']['n'])
  self.assertEqual(c['rightCensoredDepths']['n'],28);self.assertGreater(c['rightCensoredDepths']['maximumExcavationLowerBoundCm'],c['allDetections']['max'])
  self.assertGreater(c['allDetections']['meanOverHarmonic'],1.13)
 @unittest.skipUnless(os.environ.get('Q20_MAP_CACHE') and os.environ.get('Q20_REPO'),'optional original raster replay')
 def test_actual_rasters(self):
  self.assertEqual(sampleq(Path(os.environ['Q20_REPO']),Path(os.environ['Q20_MAP_CACHE']),V),G)
 @unittest.skipUnless(os.environ.get('Q20_REPO'),'optional original VIII replay')
 def test_actual_viii(self):
  with tempfile.TemporaryDirectory() as td:
   path=Path(td)/'result.json';subprocess.run(['node',str(HERE/'extract-viii.mjs'),os.environ['Q20_REPO'],str(path)],check=True);self.assertEqual(json.loads(path.read_text()),V)
if __name__=='__main__':unittest.main()
