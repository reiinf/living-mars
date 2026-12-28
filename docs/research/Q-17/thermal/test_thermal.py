from pathlib import Path
import math, json, unittest, sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import thermal as t
class ThermalIndependent(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
    cls.out=json.loads((t.HERE/'results.json').read_text());cls.cases=json.loads((t.HERE/'cases.json').read_text())['cases']
 def test_solar_geometry(self):
    for q in self.cases:self.assertAlmostEqual(t.seasons()[q['day']-1],q['Ls'],places=9)
    z=t.geographic_report(t.seasons());self.assertEqual(z['modelDays'],687)
    self.assertGreater(z['conservedLongitudeIlluminationRangeOverDay'][1],1.02);self.assertLess(z['conservedLongitudeIlluminationRangeOverDay'][0],.88)
    self.assertLess(z['rotating12CentroidAdjustmentMaxAbsPct'],.15);self.assertGreater(z['independentLonToOneDayReferenceRequiredScaleRange'][1],1.16)
    self.assertAlmostEqual(0,t.mean_insol([(0.,1.)],-math.pi,-math.pi/2),places=13)
    self.assertAlmostEqual(1/math.pi,t.mean_insol([(0.,1.)],-.6,2*math.pi-.6),places=13)
    for l in [0,90,180,270]:
       ab=t.latitude_ab(-60,-55,l);reference=t.mean_insol(ab,-math.pi,math.pi)
       for off in [0,1.3,25.]:self.assertAlmostEqual(reference,t.mean_insol(ab,off,off+2*math.pi),places=13)
 def test_thermal_harmonics(self):
    r=t.transfer_report();self.assertEqual(15,len(r))
    for h in r:
       for e in h['errors']:
          if (e['n'],e['grid'])==(96,2):
              self.assertLess(abs(e['phaseErrorDeg']),2);self.assertLess(abs(e['amplitudeErrorPct']),2)
    cold=next(x for x in r if x['linearTemperatureK']==145 and x['inertia']==100)
    self.assertGreater(abs(cold['errors'][1]['amplitudeErrorPct']),2)
    for I in [100.,436.]:
       self.assertLess(abs(t.adm(I,I)-I*(1j*t.W)**.5),1e-12)
 def test_frost_psat(self):
    for p in (1,3,6,15,30,100):
       self.assertAlmostEqual(t.p_mbar(t.frost(p)),p,places=10)
    r=t.phase_report();self.assertTrue(r['inconsistentPressureWithExhaustedGasRejected'])
    self.assertGreater(r['exhaustedIce']['aboveFrostK'],0);self.assertEqual(0,r['exhaustedIce']['remainingKgM2'])
    self.assertLess(max(abs(z['enthalpyResidualJm2']) for z in r['closedDose']),2e-5)
    rev=r['reversible'];self.assertAlmostEqual(rev['grossSubKgM2'],rev['expectedEachWayKgM2'],places=9);self.assertLess(abs(rev['endKgM2']),1e-9)
    self.assertTrue(all(z['finiteIceKgM2']>=0 and z['atmosphericMbar']>=0 for z in r['closedDose']))
 def test_exact_initial_heat(self):
    for q in self.cases:
      for g in (0,1,2,4):
        ds,c,_,_,owners=t.mesh(250,g)
        self.assertAlmostEqual(sum(ds),sum(t.TH),places=11)
        E=sum(cv*(q['openingSoil'][j]-150) for cv,j in zip(c,owners))
        E0=sum(d*(1e6 if j<2 else 1.55e6)*(q['openingSoil'][j]-150) for j,d in enumerate(t.TH))
        self.assertLess(abs(E-E0),2e-6)
 def test_isolated_energy_and_fixture(self):
    actual=t.case_report();expected=self.out['cases'];self.assertEqual(8,len(actual))
    for a,b in zip(actual,expected):
      for x,y in zip(a['daily'],b['daily']):
        for k in ('netKgM2','depositKgM2','sublimateKgM2','TsMaxK','TsMinK'):self.assertAlmostEqual(x[k],y[k],places=8)
        self.assertLess(x['maxAbsResidualJm2'],2e-5);self.assertLess(x['absSolarMeanErrorWm2'],1e-10)
        self.assertAlmostEqual(x['netKgM2'],x['depositKgM2']-x['sublimateKgM2'],places=9)
    q=actual[0]['daily'];self.assertEqual(q[1]['depositKgM2'],0);self.assertGreater(q[2]['depositKgM2'],.9);self.assertGreater(q[2]['sublimateKgM2'],.6)
 def test_saved_javascript_crosscheck(self):
    r=json.loads((t.HERE/'crosscheck.json').read_text());self.assertEqual(1160,r['steps']);self.assertLess(r['maxTsDifferenceK'],1e-8);self.assertLess(r['maxMassDifferenceKgM2'],1e-8)
 def test_saved_seasonal_causal_pairs(self):
    r=json.loads((t.HERE/'spin.json').read_text());self.assertGreater(r['globalFiniteMinGasKgM2'],100);self.assertLess(r['maxOneStepResidualJm2'],2e-5)
    self.assertEqual(8,len(r['rows']));self.assertTrue(all(u['peaks'][0]['kgM2']>191.52 for u in r['rows']));a,b=r['rows'][:2];self.assertEqual(a['peaks'][0]['earthDay'],a['peaks'][1]['earthDay']);self.assertLess(abs(a['peaks'][1]['kgM2']-a['peaks'][0]['kgM2']),.1)
    self.assertGreater(b['peaks'][1]['kgM2']-b['peaks'][0]['kgM2'],1)
if __name__=='__main__':unittest.main()
