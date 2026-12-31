"""Independent byte/coverage/physics and finite-path audit; no import Q158 model."""
from pathlib import Path
import math,json,hashlib,struct,sys,importlib.util,subprocess
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q122=load('q158v_q122','Q-122/model.py');q116=q122.q116;q80=q122.q86.q80
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
cnt=0
def check(c):
 global cnt
 cnt+=np.size(c);assert np.all(c)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
obs=json.load(open(P/'observations.json'));f=P/'tes-slices.npz';check(sha(f)==obs['archiveSHA']);raw=np.load(f,allow_pickle=False)
regs={d['region']:d for d in obs['footprints']}
for row in obs['products']:
 region=row['region'];prod=row['product'];R=regs[region];r0,r1,c0,c1=R['window'];bs=1 if prod.startswith('msk')else 2;first,last=row['byteRange']
 check(first==(r0*7200+c0)*bs);check(last==(r1*7200+c1+1)*bs-1);check(row['fullBytes']==3600*7200*bs)
 ar=raw[region+'_'+prod].tobytes();check(len(ar)==last-first+1);check(hashlib.sha256(ar).hexdigest()==row['rangeSHA256'])
 values=[];sel=bytearray()
 for i in range(r0,r1+1):
  rr=[]
  for j in range(c0,c1+1):
   off=(i*7200+j)*bs-first;part=ar[off:off+bs];val=struct.unpack('>B'if bs==1 else '>h',part)[0];rr.append(val);sel.extend(part);check(val in(0,1)if bs==1 else val==0 or 5<=val<=5000)
  values.append(rr)
 check(hashlib.sha256(sel).hexdigest()==row['selectedSHA256']);check(np.array_equal(values,row['values']))
 k=prod.replace('msk_','mask_');check(np.array_equal(values,R[k]))
for site,shift in [('hellas',(2,-2)),('valles',(0,0))]:
 d=regs[site];fp=q116.footprint(site,shift=shift);check(fp['sha']==d['MOLA_SHA']);check(fp['bounds']==d['bounds']);check(fp['A']==raw[site+'_A']);check(fp['z']==raw[site+'_z']);check(fp['parent']==d['parent'])
 b=fp['bounds'];lat=np.linspace(b['north'],b['south'],5);lon=np.linspace(b['west'],b['east'],5);r0,r1,c0,c1=d['window'];W=np.zeros_like(raw[site+'_weights'])
 # Independent rectangle intersections with original spherical physical area,
 # no input from extraction module.
 for i,j in np.ndindex(4,4):
  for m,r in enumerate(range(r0,r1+1)):
   for n,c in enumerate(range(c0,c1+1)):
    top=min(lat[i],90-r*.05);bottom=max(lat[i+1],90-(r+1)*.05)
    l=max(lon[j],c*.05-180);h=min(lon[j+1],(c+1)*.05-180)
    if top>bottom and h>l:W[i,j,m,n]=(math.sin(math.radians(top))-math.sin(math.radians(bottom)))*math.radians(h-l)
  den=W[i,j].sum();full=(math.sin(math.radians(lat[i]))-math.sin(math.radians(lat[i+1])))*math.radians(lon[j+1]-lon[j]);near(den,full,atol=1e-14)
  W[i,j]/=den
 near(W,raw[site+'_weights'],atol=1e-11);near(W.sum(axis=(2,3)),1.,atol=1e-12)
 for sensor in ('day','night'):
  a=np.array(d[sensor],float);mask=(np.array(d['mask_'+sensor])==1)&(a>=5);support=np.sum(W*mask,axis=(2,3));v=np.sum(W*a*mask,axis=(2,3));near(support,d[sensor+'_validAreaFractionByCell'],atol=1e-11)
  for i,j in np.ndindex(4,4):
   if support[i,j]>0:near(v[i,j]/support[i,j],d[sensor+'_conditionalMeanByCell'][i][j],atol=1e-8)
   else:check(d[sensor+'_conditionalMeanByCell'][i][j]is None)
  area=fp['A'];near((area*support).sum()/area.sum(),d[sensor+'_footprintCoverage'],atol=1e-11);near((area*v).sum()/(area*support).sum(),d[sensor+'_validAreaWeightedMean'],atol=1e-8)
ins=regs['insight'];check(ins['window']==[math.floor((90-ins['bounds']['latitude'])*20)]*2+[math.floor((ins['bounds']['longitude']+180)*20)]*2)
check(regs['hellas']['day_footprintCoverage']>1-1e-12);check(regs['hellas']['night_footprintCoverage']>1-1e-12);check(regs['valles']['night_footprintCoverage']<.8)
d=json.load(open(P/'results.json'));check(sha(P/'model.py')==d['modelSHA']);check(sha(P/'observations.json')==d['observationsSHA']);check(sha(P/'thermal-response.npz')==d['thermalArchiveSHA'])
th=np.load(P/'thermal-response.npz');times=th['times'];depths=th['depths'];Omega=2*math.pi/88775.;maxT=0.
for r in d['thermal']:
 R=regs[r['region']];k=r['passName'];target=R.get(k+'_validAreaWeightedMean',float(R[k][0][0]));near(target,r['apparentTI'])
 cvlo,cvhi=1100*595.5,1600*800;near(r['conditionalCvRange'],[cvlo,cvhi]);near(r['thermalConductivityAtMeanRange'],[target**2/cvhi,target**2/cvlo])
 for m,name in [(r['materialA'],'connected'),(r['materialB'],'constricted')]:
  cv=m['grainDensity']*(1-m['porosity'])*m['cp'];near(cv,m['Cv']);near(math.sqrt(m['thermalConductivity']*cv),target,atol=1e-11)
  alpha=m['thermalConductivity']/cv;root=np.sqrt(1j*Omega/alpha)
  # Complex admittance heat flux F=−lambda*dT/dz, independent analytic
  # solution. Verify flux and phase through complex derivative at z=0.
  response=50/(m['thermalConductivity']*root)*np.exp(1j*Omega*times[None,:]-root*depths[:,None]);near(response.real,th[r['region']+'_'+k+'_'+name],atol=2e-13)
  near(m['thermalConductivity']*root*response[0],(50*np.exp(1j*Omega*times)),atol=1e-11)
  # Poiseuille series channel hydraulic conductance, independent equivalent
  # radius integration. Same body radius and pore volume; bottleneck differs.
  a=m['nominalChannelRadiusM'];b=m['constrictionRadiusM'];frac=m['constrictionFraction'];tau=m['tortuosityProxy'];phi=m['connectedIncrement'];res=(1-frac)/a**4+frac/b**4;n=phi/(math.pi*a*a);kcalc=n*math.pi/(8*tau*res)
  near(kcalc,m['kTarget'],rtol=1e-12);near(kcalc,m['kFromGeometry'],rtol=1e-12);check(phi<=m['porosity']);near(2*.072*math.cos(math.radians(m['nominalWettingAngleDeg']))/a,m['PcProxy'],atol=1e-9)
  check(1100<=m['bulkDensity']<=1600);check(595.5<=m['cp']<=800)
 check(r['materialA']['porosity']!=r['materialB']['porosity']);near(r['materialA']['Cv'],r['materialB']['Cv']);near(r['materialA']['thermalConductivity'],r['materialB']['thermalConductivity']);near(r['materialA']['kTarget']/r['materialB']['kTarget'],1e4,atol=1e-10)
 diff=float(np.max(abs(th[r['region']+'_'+k+'_connected']-th[r['region']+'_'+k+'_constricted'])));maxT=max(maxT,diff);near(diff,0.,atol=1e-12)
# Independent conversion of prior audited primary clean-sand lab summaries.
s=d['terrestrial'];f=D/'Q-26/sources/observations.json';check(sha(f)==s['sourceSHA']);a=json.load(open(f));ff=D/'Q-26/solver/results.json';check(sha(ff)==s['Q26FitSHA']);fit=json.load(open(ff))['laboratory']['fit']
for r in s['ranges']:
 rows=[x for x in a['table1_rows']if x[0]==r['material']];K=[x[9]*1e-4*.001/(1000*9.81)for x in rows];near(r['intrinsicPermeabilityNominalM2Range'],[min(K),max(K)]);near(r['fittedPcFrom10cmPa'],next(x['pcPa']for x in fit if x['soil']==r['material']))
# Independent Q26 original native stage and original Q80 full-face replay on
# archived actual Q152 state. No Q158 model import, no new water or sources.
p=subprocess.Popen(['node',str(D/'Q-152/native.mjs')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
src_results=D/'Q-152/results.json';src=json.load(open(src_results));summary={}
for r in d['replays']:
 check(sha(src_results)==r['sourceQ152ResultsSHA']);old=next(c for c in src['cases']if c['label']==r['label']);check(r['config']==old['config']);check(r['sourceSha'] if 'sourceSha'in r else r['sourceSHA']==old['sourceSha'])
 arfile=P/r['archive'];check(sha(arfile)==r['archiveSHA']);a=np.load(arfile);fp=q116.footprint('hellas',shift=(2,-2));A=fp['A'];C=np.load(D/'Q-149/warm_mobile-opening.npz')['C'];gross=0.;last=None
 for n,stage in enumerate(r['steps']):
  oldmeta=old['archives'][n+1];of=D/'Q-152'/oldmeta['file'];check(sha(of)==stage['sourceSHA']==oldmeta['sha256']);x=np.load(of);stage0=old['series'][n];tr=stage0['trap']
  check(stage['qOutSHA']==stage0['qOutSHA']);check(stage['qInSHA']==stage0['qInSHA']);check(stage['matchedFullLocalArrays']>40)
  if last is not None:check(stage['qInSHA']==last)
  last=stage['qOutSHA']
  for k in ('pore_dm','pore_frontAfter','pore_poreAfter','route_T1','route_I1','route_L1','route_tag1','fall','contact_dm','pore_poreHAfter','pore_poreTagAfter'):check(a[f'st{n}_'+k]==x[k])
  p.stdin.write(json.dumps(tr['inputs'],allow_nan=False)+'\n');p.stdin.flush();res=json.loads(p.stdout.readline());check(res['ok']);check(res['out']==tr['outputs'])
  dm=np.array([v['dm']for v in res['out']]).reshape(A.shape);near(dm,x['pore_dm']);near(x['pore_poreAfter']-x['pore_poreBefore'],dm,atol=1e-8)
  near(x['pore_poreAfter'],A*r['config']['fraction']*.25*1000*x['pore_frontAfter'],atol=1e-7)
  srcice=q80.q74.Ice(0,float(fp['g'].z[0]),float(A.flat[0]),0.,1.,270.,1.)
  rr=q80.ThermalRouting(fp['g'],srcice,x['pore_T1'],C,initial_ice=x['pore_I1'],initial_liquid=x['pore_L1']).simulate([],0.,duration_s=r['config']['dt'],thermal_dt_s=r['config']['dt'],route_dt_s=r['config']['dt'],enabled=False,record=1)
  near(rr['temperature'],x['route_T1'],atol=2e-10);near(rr['liquid'],x['route_L1'],atol=1e-8);near(rr['ice'],x['route_I1'],atol=1e-8);near(rr['rows'][-1]['gross_face_water_kg'],stage0['route']['grossKg'],atol=1e-8);check(rr['rows'][-1]['source_debit_kg']==0.)
  gross+=rr['rows'][-1]['gross_face_water_kg'];check(max(stage['wholeRelative'])<2e-11);near(gross,stage['cumulativeGrossFaceKg'],atol=1e-7)
 near(r['finalTrappedKg'],old['finalTrappedKg'],atol=1e-8);near(r['finalMobileKg'],old['finalMobileKg'],atol=1e-8);near(r['cumulativeGrossKg'],old['cumulativeGrossKg'],atol=1e-8)
 summary[r['label']]=dict(grossKg=gross,trappedKg=r['finalTrappedKg'],mobileKg=r['finalMobileKg'])
p.stdin.close();p.wait(timeout=5)
check(summary['fast']['grossKg']==0.);check(summary['slow']['grossKg']>0.);check(summary['limited_contact']['grossKg']>0.)
(P/'verification.json').write_text(json.dumps(dict(passed=True,checks=cnt,maxEqualThermalResponseMismatchK=maxT,actualQ152ReplayCases=summary),indent=2,allow_nan=False)+'\n');print('PASS',cnt)
