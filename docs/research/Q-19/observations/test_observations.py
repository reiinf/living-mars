import unittest,json,math,hashlib,csv,io,xml.etree.ElementTree as ET,statistics as st,pathlib
from common import *
from fetch import ROOT,WORK,SOLS
from phoenix import read as phx_read
from join_phoenix import join,MET
from meda import read_product,getpaths
class Q19(unittest.TestCase):
 def test_mars24(self):
  z,e=utc_ls(dt.datetime(2000,1,6,tzinfo=dt.timezone.utc),64.184)
  self.assertAlmostEqual(z,277.18758,places=4);self.assertAlmostEqual(e,-.34585,places=4)
 def test_true_geometry(self):
  self.assertGreater(sun_el(68.2,100,0),0);self.assertLess(sun_el(18.44,70,0),0)
  self.assertEqual(phase(0),'twilight');self.assertEqual(binindex(23.999),71)
 def test_ice(self):
  self.assertAlmostEqual(sat_ice(210),.70,delta=.1);self.assertAlmostEqual(sat_mk(210),sat_ice(210),delta=.01)
 def test_phx(self):
  j=json.loads((ROOT/'phoenix.json').read_text());self.assertEqual(j['counts']['raw'],105938);self.assertEqual(sum(r['n']['pH2OPa'] for r in j['rows']),j['counts']['selected']);self.assertLess(j['equationCheck']['maxRelativeBuckP'],1e-4);self.assertLess(j['equationCheck']['maxRelativeMurphyKoopP'],.01)
  for r in j['rows']:
   self.assertEqual(r['split'],split('Phoenix',r['sol']));self.assertIsNone(r['tSurfaceK']);self.assertIsNone(r['pPa']);self.assertTrue(r['humidityValid']);self.assertGreater(r['pH2OPa'],0);self.assertGreater(r['pH2OErrorPa'],0)
   self.assertLessEqual(r['support']['pH2OPa']['firstLTST'],r['support']['pH2OPa']['lastLTST'])
  if (WORK/'phoenix.csv').exists():self.assertEqual(j,phx_read())
 def test_phx_join(self):
  j=json.loads((ROOT/'phoenix-joined.json').read_text());self.assertEqual(len(j['rows']),len({(r['sol'],r['bin']) for r in j['rows']}));self.assertTrue(all(r['tSurfaceK'] is None for r in j['rows']));self.assertTrue(all(not r['forcingValid'] for r in j['rows']));self.assertEqual(sum(r['humidityValid'] for r in j['rows']),569);self.assertEqual(sum(r['humidityValid'] and r['airForcingValid'] for r in j['rows']),561)
  self.assertTrue(any(r['airForcingValid'] and not r['humidityValid'] for r in j['rows']))
  if MET.exists(): self.assertEqual(j['rows'],join(json.loads((ROOT/'phoenix.json').read_text()),json.loads(MET.read_text())))
 def test_meda_qc(self):
  j=json.loads((ROOT/'meda.json').read_text());rs=j['rows'];self.assertEqual(len(rs),len({(r['sol'],r['bin']) for r in rs}));self.assertEqual(len(j['sources'])+len(j['missing']),144);self.assertLess(j['maxZenithDifferenceDeg'],1.5)
  for r in rs:
   self.assertEqual(r['split'],split('Jezero',r['sol']));self.assertEqual(r['sensorHeightM'],1.5)
   if r['humidityValid']:
    self.assertEqual(r['phase'],'night');self.assertGreater(r['pH2OPa'],0);self.assertGreater(r['rhIcePctSensor'],2.5);self.assertGreater(r['vmrPpm'],0);self.assertNotEqual(r['sol'],345)
   if r['phase']!='night':self.assertIsNone(r['pH2OPa']);self.assertIsNone(r.get('authorPH2OPa'))
   if r['sol'] in range(138,149):self.assertIsNone(r['tSurfaceK']);self.assertFalse(r['forcingValid'])
   self.assertFalse(r['forcingStrict']);self.assertIsNone(r['pErrorPa'])
   if r['forcingValid']:
    self.assertTrue(r['surfaceBrightnessNotKinetic']);self.assertTrue(all(r['support'][k]['n']>=30 for k in ('tSurfaceK','tAirK','pPa')))
   if r.get('authorPH2OPa') is not None:self.assertGreater(r['authorPH2OErrorPa'],0)
 def test_all_pds_pins(self):
  j=json.loads((ROOT/'meda.json').read_text());n=0
  for src in j['sources']:
   p=WORK/pathlib.Path(src['url']).name;l=WORK/pathlib.Path(src['label']).name
   if not p.exists() or not l.exists():continue
   raw=p.read_bytes();xml=l.read_bytes();self.assertEqual(len(raw),src['bytes']);self.assertEqual(hashlib.sha256(raw).hexdigest(),src['sha256']);self.assertEqual(hashlib.sha256(xml).hexdigest(),src['labelSha256']);self.assertEqual(hashlib.md5(raw).hexdigest(),src['md5']);n+=1
  if not n:self.skipTest('raw archive omitted by design')
  self.assertEqual(n,len(j['sources']))
 def test_fmi_pins(self):
  j=json.loads((ROOT/'meda.json').read_text());n=0
  for src in j['authorSources']:
   p=WORK/('fmi-vmr60.txt' if 'VMR_' in src['url'] else 'fmi-rhair.txt')
   if not p.exists():continue
   raw=p.read_bytes();self.assertEqual(hashlib.md5(raw).hexdigest(),src['md5']);self.assertEqual(hashlib.sha256(raw).hexdigest(),src['sha256']);n+=1
  if not n:self.skipTest('author raw files absent')
  self.assertEqual(n,len(j['authorSources']))
if __name__=='__main__':unittest.main()
