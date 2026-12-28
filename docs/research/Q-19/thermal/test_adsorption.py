from pathlib import Path
import math,sys,unittest,json
sys.path.insert(0,str(Path(__file__).parent))
import adsorption as a
class IndependentAdsorption(unittest.TestCase):
 def setUp(self):self.r=json.loads((a.HERE/'results.json').read_text())
 def test_saturation_distinction(self):
    self.assertAlmostEqual(a.frost(200),.16269,places=4)
    for x in self.r['saturation']:self.assertLess(x['icePa'],x['liquidRefPa'])
    self.assertLess(a.frost(200)/a.supercooled(200),.55)
 def test_weak_isotherm_domains_enthalpy(self):
    for k in ('J97','ZQ97'):
        self.assertEqual(a.qeq(k,200,0),0)
        self.assertGreater(a.qeq(k,200,.1),a.qeq(k,243,.1))
        self.assertGreater(a.qeq(k,200,.1),a.qeq(k,200,.05))
        with self.assertRaises(ValueError):a.qeq(k,200,.5)
        with self.assertRaises(ValueError):a.qeq(k,243,-.01)
        with self.assertRaises(ValueError):a.qeq(k,273,50)
        item=self.r['isotherms'][k];self.assertAlmostEqual(item['vanTHoffRecoveredKJmol'],item['HadsKJmol'],places=9)
        for z in item['rows']:self.assertLess(abs(z['dqdpNumeric']/z['dqdpExact']-1),1e-8)
 def test_measurement_anchor_order(self):
    z=a.measured_anchors()['anchors'];self.assertEqual(2,len(z))
    self.assertTrue(all(-.5<=x<=.5 for row in z for x in row['derivedRelativeToReported'].values()))
 def test_langmuir(self):
    for mineral in ('JSC-Mars1','ferrihydrite'):
       item=self.r['fixedTLab'][mineral];self.assertLess(item['lowPKdTimescaleS'],120)
       self.assertAlmostEqual(item['check'],0,places=12)
    self.assertTrue(8<self.r['fixedTLab']['ferrihydrite']['waterEquivalentPrMicronsIn2p5mmAtPoint1Pa']<11)
 def test_no_hidden_inventory(self):
    for z in self.r['finiteNearBox']:
      self.assertAlmostEqual(z['openingGasKgM2']+z['openingAdsKgM2'],z['totalKgM2'],places=12)
      for k in ('eqCold','eqHot','lockedCold','dryHot'):
        x=z[k];G,A,F=(x[y]for y in ('vaporKgM2','adsKgM2','frostKgM2'))
        self.assertGreaterEqual(min(G,A,F),0)
        self.assertAlmostEqual(G+A+F,z['totalKgM2'],places=12)
        self.assertLessEqual(x['RHiceSoil'],1+1e-10)
    r=a.solve(0,.01,1,200,200,'J97');self.assertEqual(0,r['pPa']);self.assertEqual(0,r['adsKgM2'])
 def test_kinetic_and_reversibility(self):
    for k in ('J97','ZQ97'):
        rs=[x for x in self.r['cycle'] if x['iso']==k]
        for x in rs:
          end=x['terminal'];self.assertLess(x['maxPhaseLedgerResidualJm2'],1e-7)
          self.assertAlmostEqual(sum(end[y]for y in('adsKgM2','vaporKgM2','frostKgM2')),x['totalKgM2'],places=12)
          if x['tauS']==0:self.assertAlmostEqual(x['grossAdsKgM2'],x['grossDesorbKgM2'],places=12)
        for tau in (500,2000,10000):
          # high-resolution convergence is numerical assurance, not inferred physical time constant
          rows=[x for x in rs if x['tauS']==tau]
          self.assertLess(abs(rows[-1]['minPpa']-rows[-2]['minPpa']),1e-5)
 def test_energy_and_frost(self):
    r=self.r['energy'];self.assertLess(abs(r['oneGramPath']['sumMinusDirectJ']),1e-10)
    self.assertGreater(r['states'][1]['state']['frostKgM2'],.0005)
    self.assertLess(r['states'][1]['state']['adsKgM2'],r['states'][0]['state']['adsKgM2'])
    self.assertLess(max(abs(z['energyResidualJm2'])for z in r['states']),1e-7)
    for i in (0,2,4):self.assertAlmostEqual(r['states'][i]['finalCommonTK'],200,places=10)
    self.assertLess(r['halfPowerRoot']['errorPa'],1e-10)
 def test_access_depth_not_bare_diffusion(self):
    for r in self.r['access']:
      self.assertGreater(r['bufferStorageRatio'],1e4)
      for x in r['conductivityCases']:self.assertLess(x['skinDepthM'],x['skinNoSorptionM']/100)
if __name__=='__main__':unittest.main()
