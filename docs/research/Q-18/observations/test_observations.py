import json,unittest,math,pathlib,hashlib,collections,re
from extract import *
class FixtureTest(unittest.TestCase):
 def test_model_sector_orientation(self):
  self.assertEqual(sector(-50.001,0),0);self.assertEqual(sector(-55,359.999),11);self.assertEqual(sector(-55.001,0),12);self.assertEqual(sector(-60,-30.001),22)
 def test_lt_sign(self):
  self.assertAlmostEqual(lt(-133.44748,24.03860),.062539*24,places=4)
  self.assertEqual(lt(0,0),12);self.assertEqual(lt(-180,0),0);self.assertEqual(lt(15,0),13)
  self.assertAlmostEqual(circmean([23.8,.2],24,0),0)
 def test_zenith(self):
  self.assertGreater(solarcos(-57.5,-25,12),0);self.assertLess(solarcos(-57.5,-25,0),0)
 def test_synthetic_fixed_width(self):
  a=dict(quality=0,clock=1,Ls=270,orbit=1,gqual=0,solarLat=-25,solarLon=0,profileLT=.625,profileLon=45,lat=-57,lon=45,T=200,TErr=1,dust=.06,dustErr=.01,ice=.02,iceErr=.003,P=600,PErr=10,rqual=0,pqual=0,tqual=0,dqual=0,iqual=0,squal=0,oqual=10)
  def make(a):
   row=bytearray(b' '*1048)
   for k,v in a.items():
    start,n=FIELDS[k];row[start-1:start-1+n]=str(v).rjust(n).encode()
   return bytes(row)
  c=collections.Counter();r=row_metrics(make(a),c);self.assertEqual((r['sector'],r['hour'],r['phase'],r['view']), (13,15,'day','nadir'))
  for k,v in [('gqual',4),('dust',.2),('iceErr',.1),('TErr',3),('profileLT',.125),('squal',9)]:
   self.assertIsNone(row_metrics(make(dict(a,**{k:v})),collections.Counter()))
  cold=row_metrics(make(dict(a,T=160)),collections.Counter());self.assertIsNotNone(cold); self.assertLess(cold['T'],165)
 def test_fixed_label_fields(self):
  p=WORK/'DDR1.FMT'
  if not p.exists():self.skipTest('source schema cache absent')
  expected={}
  for obj in re.findall(r'OBJECT\s*= COLUMN\s+(.*?)END_OBJECT\s*= COLUMN',p.read_text(),re.S):
   name=re.search(r'NAME\s*=\s*(\w+)',obj).group(1)
   expected[name]=(int(re.search(r'START_BYTE\s*=\s*(\d+)',obj).group(1)),int(re.search(r'BYTES\s*=\s*(\d+)',obj).group(1)))
  mapping=dict(quality='1',clock='SCLK',Ls='L_S',orbit='ORB_NUM',gqual='GQUAL',solarLat='SOLAR_LAT',solarLon='SOLAR_LON',profileLT='LTST',profileLon='PROFILE_LON',lat='SURF_LAT',lon='SURF_LON',T='T_SURF',TErr='T_SURF_ERR',dust='DUST_COLUMN',dustErr='DUST_COLUMN_ERR',ice='H2OICE_COLUMN',iceErr='H2OICE_COLUMN_ERR',P='P_SURF',PErr='P_SURF_ERR',rqual='RQUAL',pqual='P_QUAL',tqual='T_QUAL',dqual='DUST_QUAL',iqual='H2OICE_QUAL',squal='SURF_QUAL',oqual='OBS_QUAL')
  self.assertEqual(FIELDS,{k:expected[v] for k,v in mapping.items()})
 def check_fixture(self,path,MY):
  j=json.loads(path.read_text());self.assertEqual(j['my'],MY);self.assertEqual(j['counts']['files'],len(j['files']));self.assertEqual(len(j['files'])+len(j['missing']),j['plannedFiles']);self.assertEqual(sum(f['records'] for f in j['files']),j['counts']['records'])
  rows=j['rows'];self.assertEqual(len(rows),len({(r['sector'],r['lsBin'],r['hour'],r['phase'],r['view'],r['selection']) for r in rows}))
  for r in rows:
   self.assertGreaterEqual(r['n'],r['nPass']);self.assertLessEqual(r['Tq25'],r['T']);self.assertLessEqual(r['T'],r['Tq75']);self.assertEqual(sector(r['latMean'],r['lonMean']),r['sector']);self.assertLessEqual(r['dustMean']+r['dustErrMean'],.120001);self.assertLessEqual(r['iceMean']+r['iceErrMean'],.080001);self.assertLessEqual(r['TErrMean'],2);self.assertEqual(r['my'],MY)
   if r['selection']=='warm':self.assertGreater(r['TMin'],165);self.assertGreaterEqual(r['lsBin'],240)
   self.assertLessEqual(abs(((r['LTMean']-r['hour']+12)%24)-12),.500001)
  self.assertEqual(sum(r['n'] for r in rows if r['selection']=='allqc'),j['counts']['clearQC']-j['counts'].get('duplicate',0));self.assertEqual(sum(r['n'] for r in rows if r['selection']=='warm'),j['counts']['warm']-j['counts'].get('duplicateWarm',0))
  if all((WORK/(f['id']+'.TAB')).exists() and (WORK/(f['id']+'.LBL')).exists() for f in j['files']):
   paths=[(f['id'][:8],int(f['id'][8:10])) for f in j['files']];regenerated=parse(paths,MY)
   self.assertEqual(j['rows'],regenerated['rows']);self.assertEqual(j['files'],regenerated['files']);self.assertEqual(j['support'],regenerated['support'])
 def test_MY32(self):self.check_fixture(ROOT/'mcs.json',32)
 def test_MY35(self):self.check_fixture(ROOT/'mcs-reserve.json',35)
if __name__=='__main__':unittest.main()
