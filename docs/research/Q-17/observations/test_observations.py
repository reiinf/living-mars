#!/usr/bin/env python3
'''Offline package integrity, geometry, masks, real measurements and optional deterministic rescore.'''
from pathlib import Path
from types import SimpleNamespace
import unittest,json,tempfile,hashlib,copy
import numpy as np
from get import H,check_payload
from crism import vic,pixel_stats
from score import build

def j(n):return json.loads((H/n).read_text())
class Obs(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.cr=j('crism.json');cls.te=j('tes.json');cls.sc=j('scores.json');cls.nat=j('crism-native.json');cls.full=j('crism-full-native.json') if (H/'crism-full-native.json').exists() else None
 def test_geometry_real_and_not_mirrored(self):
  x=j('orientation.json')['medianElevationM'];self.assertLess(x['HellasE'],-4000);self.assertGreater(x['controlW'],0);self.assertGreater(x['OlympusW'],10000);self.assertLess(x['controlE'],0);self.assertEqual(self.cr['projection'],j('orientation.json'))
 def test_no_data_not_zeros(self):
  a=np.array([[-9999,0],[1,.5]],dtype=float);k=pixel_stats(a,-50,1);self.assertEqual(k['nValid'],3);self.assertEqual(k['nSubcells'],3);self.assertLess(k['supportFraction'],1);self.assertNotEqual(k['pMean'],None)
  b=pixel_stats(np.full((4,4),-9999.),-50,2);self.assertIsNone(b['pMean']);self.assertEqual(b['nValid'],0)
  with self.assertRaises(AssertionError):pixel_stats(np.ones((4,4))*3,-50,2)
 def test_vicar_semantics_and_truncation(self):
  header=('LBLSIZE=192 HOST=\'PC\' INTFMT=\'LOW\' REALFMT=\'RIEEE\' FORMAT=\'REAL\' RECSIZE=8 ORG=\'BSQ\' NL=2 NS=2 NB=1 NBB=0 NLB=0 ').encode().ljust(192);a=np.array([[-9999,0],[.5,1]],dtype='<f4');x=header+a.tobytes();check_payload(x,b'LBLSIZE');
  with self.assertRaises(AssertionError):check_payload(x[:-1],b'LBLSIZE')
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'v';p.write_bytes(x);b,s=vic(p,2,2);np.testing.assert_equal(a,b);self.assertEqual(s,hashlib.sha256(a.tobytes()).hexdigest());p.write_bytes(x[:-1]);
   with self.assertRaises(AssertionError):vic(p,2,2)
 def test_all_crism_units_and_support(self):
  a=self.cr['rows'];self.assertEqual(len(a),864);self.assertEqual(len({(q['lat0'],q['lon0E'],q['Ls0']) for q in a}),864);self.assertEqual(sum(r['nValid'] for r in a),388946);self.assertEqual(sum(r['nSampled'] for r in a),8294400);self.assertEqual(sum(r['pMean'] is None for r in a),277);self.assertEqual(sum(r['nSubcells']>=30 for r in a),212);self.assertEqual(len(self.cr['pins']),36);self.assertEqual(set(x['ls'] for x in self.cr['pins']),set(range(0,360,10)))
  for r in a:self.assertEqual(r['pMean'] is None,r['nValid']==0);self.assertEqual(r['localHour'],15);self.assertEqual(r['nSampled'],9600);self.assertIn(r['lat0'],(-60,-55));self.assertIn(r['lon0E'],range(0,360,30));self.assertLessEqual(r['nSubcells'],150);self.assertTrue(0<=r['supportFraction']<=1);self.assertTrue(r['pMean'] is None or 0<=r['pMean']<=1)
 def test_pinned_public_queries(self):
  for p in self.cr['pins']:self.assertEqual(len(p['dataSHA256']),64);self.assertTrue(p['url'].startswith('https://ms-mars.mars.asu.edu/'));self.assertIn('image/vicar',p['url']);self.assertIn(f"{p['ls']}-{p['ls']+10}",p['url']);self.assertEqual(p['shape'],[80,2880]);
  for z in self.te['pins']:
   for k in ('g','b'):self.assertTrue(z[k]['url'].startswith('https://pds-geosciences.wustl.edu/mgs/'));self.assertEqual(len(z[k]['sha256']),64);self.assertEqual(z[k]['PRODUCT_ID'],f"TES{z['v']}01")
 def test_locally_cached_public_primary_bytes_if_available(self):
  # The independent audit can materialize ALL source bytes; public code runs offline without them.
  work=H/'work';seen=0
  for x in self.cr['pins']:
   p=work/f"c_{x['ls']:03}_8ppd.vic"
   if p.is_file():self.assertEqual(vic(p,2880,80)[1],x['dataSHA256']);seen+=1
  for x in self.te['pins']:
   for k,label in [('geo','g'),('bol','b')]:
    p=work/f"{k}{x['v']}.tab"
    if p.is_file():self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),x[label]['sha256']);seen+=1
  for x in self.nat['pins']:
   p=work/f"n_{x['ls']:03}_{x['lon0E']:03}.vic"
   if p.is_file():self.assertEqual(vic(p,64,640)[1],x['dataSHA256']);seen+=1
  if self.full:
   for x in self.full['pins']:
    parts=x['sourcePieces']
    if len(parts)==1:
     p=work/f"whole_{x['Ls0']:03}_{x['lon0']+180:03}.vic"
     if p.is_file():self.assertEqual(vic(p,1920,640)[1],x['dataSHA256']);seen+=1
    else:
     for ix,z in enumerate(parts):
      p=work/f"tile_{x['Ls0']:03}_{x['lon0']+180+15*(ix%2):03}_{55+5*(ix//2)}.vic"
      if p.is_file():self.assertEqual(vic(p,960,320)[1],z['dataSHA256']);seen+=1
  if not seen:self.skipTest('source rasters are legitimately not distributed; download to verify pins')
 def test_tes_real_clock_temperature_geometry(self):
  a=self.te['rows'];self.assertEqual(len(a),376);self.assertEqual(sum(r['nGeometry'] for r in a),15839);self.assertEqual(sum(r['nPass'] for r in a),492);self.assertNotIn(1332,{x['v'] for x in self.te['pins']});self.assertEqual(len(self.te['pins']),11);self.assertEqual(sum(x['Tvalid']==0 for x in self.te['counts']),1);self.assertLess(self.te['maxAbsGeometryLTDisagreementHours'],.0014)
  for r in a:self.assertEqual(r['my'],26);self.assertTrue(r['Ls0']<=r['LsMin']<=r['LsMean']<=r['LsMax']<r['Ls1']);self.assertTrue(r['localHour']-1<=r['LtMin']<=r['LtMax']<r['localHour']+1);self.assertTrue(r['minPixelK']<=r['TbK']<=r['maxPixelK']);self.assertTrue(r['nPass']<=r['nGeometry'])
 def test_native_missing_and_resolution_are_admitted(self):
  nr=self.nat['rows'];self.assertEqual(len(nr),96);self.assertEqual(sum(r['nValid'] for r in nr),69720);self.assertEqual(sum(r['nSampled'] for r in nr),1966080);self.assertEqual(set(z['Ls0'] for z in nr),{20,80,140,200});self.assertEqual(self.sc['native']['sameStripN'],26);self.assertGreater(self.sc['native']['sameStripMAE'],.1)
 def test_native_full_when_shipped(self):
  if self.full is None:self.skipTest('full native subset not distributed')
  rr=self.full['rows'];self.assertEqual(len(rr),96);self.assertEqual(len(self.full['pins']),48);self.assertEqual(len({(r['Ls0'],r['lat0'],r['lon0E']) for r in rr}),96);self.assertEqual(self.full['nativePPD'],64);self.assertEqual(sum(r['nSampled'] for r in rr),96*30*5*64*64);self.assertTrue('fullNative' in self.sc)
  for r in rr:self.assertEqual(r['nPossibleSubcells'],150);self.assertEqual(r['pMean'] is None,r['nValid']==0)
 def test_not_mistaking_warming_for_longitude_skill(self):
  for th,a in self.sc['CRISM']['thresholds'].items():self.assertEqual(set(a),{'C1','Cmean','C3'});self.assertEqual(a['C1']['N'],212);self.assertEqual(a['C3']['centeredN'],202);self.assertGreater(a['C3']['centeredRMS'],a['Cmean']['centeredRMS']);
  self.assertAlmostEqual(self.sc['CRISM']['thresholds']['1']['C3']['mae'],.332210438860217,7);self.assertAlmostEqual(self.sc['TES']['hours']['2']['cells']['C3']['biasK'],-8.2945510837,5);self.assertAlmostEqual(self.sc['TES']['hours']['14']['cells']['C3']['maeK'],8.2300705349,5);self.assertEqual(self.sc['TES']['nMatched'],376)
 def test_independent_rescore_if_sibling_model_present(self):
  picks=[H.parent/'model'/'sector-daily.json.gz',H.parent/'mars-q17-model'/'sector-daily.json.gz'];p=next((x for x in picks if x.is_file()),None)
  if p is None:self.skipTest('standalone observation-only directory; give score.py model path for replay')
  o=build(SimpleNamespace(root=H,model=p));self.assertEqual(o,self.sc)
if __name__=='__main__':unittest.main()
