"""Observationally anchored thermal response, explicit non-identifiability of
hydraulic geometry, and actual Q152 moving finite path replay. No new forcing."""
from pathlib import Path
import math,json,hashlib,sys,importlib.util,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q152=load('q158_q152','Q-152/model.py')
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def arch(path,ar):
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())

def material(phase,ti,k):
 # Equal Cv, same I implies equal thermal conductivity AND diffusivity.
 # Explicit different dry porosity and cp, both within declared conditional
 # in-situ inspired windows, not inferred Mars grain structure.
 rhoS=3200.;phi,cp=(.50,630.)if phase=='connected'else(.60,787.5)
 rho=rhoS*(1-phi);cv=rho*cp;lam=ti**2/cv
 tau=2.;phi_flow=.25;r=math.sqrt(8*tau*1e-11/phi_flow);beta=.01
 # Tube hydraulic resistance adds in series with a short throat. Equal large
 # pore body and wetting-front proxy; topology changes saturated resistance.
 # No claim of calibrated transient pore-front capillary pressure.
 ratio=1e-11/k;rb=r*(beta/(ratio-1+beta))**.25 if ratio>1 else r
 k_geo=phi_flow*r*r/(8*tau)/((1-beta)+beta*(r/rb)**4)
 omega=2*math.pi/88775.;skin=math.sqrt(2*lam/(cv*omega));gamma=.072;Pc=1000.;cos=Pc*r/(2*gamma)
 return dict(material=phase,TI=float(ti),grainDensity=rhoS,porosity=phi,bulkDensity=rho,cp=cp,Cv=cv,thermalConductivity=lam,diffusivity=lam/cv,skinDepthM=skin,connectedIncrement=.25,nominalChannelRadiusM=r,constrictionFraction=beta,constrictionRadiusM=rb,tortuosityProxy=tau,kTarget=k,kFromGeometry=k_geo,PcProxy=Pc,nominalWettingAngleDeg=math.degrees(math.acos(cos)),thermalAdmittanceReal=ti*math.sqrt(omega/2),thermalAdmittanceImag=ti*math.sqrt(omega/2))

def thermal(obs):
 cvmin=1100.*595.5;cvmax=1600.*800.;depths=np.array([0.,.01,.05,.1]);times=np.linspace(0,88775.,97);w=2*math.pi/88775.;F=50.;rows=[];arrays={'depths':depths,'times':times}
 for x in obs['footprints']:
  for k in ('day','night'):
   ti=x.get(k+'_validAreaWeightedMean',float(x[k][0][0]))
   if ti is None:continue
   cov=x.get(k+'_footprintCoverage',1.);values=np.asarray(x[k],float);mask=np.asarray(x['mask_'+k],bool);valid=values[mask & (values>=5)]
   # This inversion of an area-weighted apparent index is a conditional
   # diagnostic, not averaging nonlinear radiances or infilling missing data.
   # The two times of day are not simultaneously fitted by one homogeneous I.
   ma=material('connected',ti,1e-11);mb=material('constricted',ti,1e-15)
   y=[]
   for m in (ma,mb):
    scale=F/(ti*math.sqrt(w));skin=m['skinDepthM'];resp=scale*np.exp(-depths[:,None]/skin)*np.cos(w*times[None,:]-depths[:,None]/skin-math.pi/4);y.append(resp)
   if np.max(abs(y[0]-y[1]))>1e-12:raise ArithmeticError('equal effective thermal response')
   prefix=x['region']+'_'+k;arrays[prefix+'_connected']=y[0];arrays[prefix+'_constricted']=y[1]
   rows.append(dict(region=x['region'],passName=k,coverage=cov,apparentTI=ti,nativeValidMin=float(valid.min()),nativeValidMax=float(valid.max()),conditionalCvRange=[cvmin,cvmax],thermalConductivityAtMeanRange=[ti**2/cvmax,ti**2/cvmin],conditionalLambdaAcrossNativeValidRange=[float(valid.min())**2/cvmax,float(valid.max())**2/cvmin],materialA=ma,materialB=mb,analyticAmplitudeK=float(F/(ti*math.sqrt(w))),maxResponseMismatchK=float(np.max(abs(y[0]-y[1])))))
 arch(P/'thermal-response.npz',arrays);return rows
def terrestrial():
 # No redistribution of source tables: summarize already audited Q26 primary
 # experiment, convert observed hydraulic conductivity with declared nominal
 # Earth water viscosity. Distinguish fitted Pc from measured K.
 f=D/'Q-26/sources/observations.json';a=json.load(open(f));lab=json.load(open(D/'Q-26/solver/results.json'))['laboratory'];rows=[]
 for soil in sorted({r[0]for r in a['table1_rows']}):
  x=[r for r in a['table1_rows']if r[0]==soil];fit=next(f for f in lab['fit']if f['soil']==soil);K=[v[9]*1e-4 for v in x];ks=[v*.001/(1000*9.81)for v in K]
  rows.append(dict(material=soil,grainD50Um=x[0][1],porosityRange=[min(v[5]for v in x),max(v[5]for v in x)],thetaIncrementRange=[min(v[7]for v in x),max(v[7]for v in x)],intrinsicPermeabilityNominalM2Range=[min(ks),max(ks)],fittedPcFrom10cmPa=fit['pcPa']))
 return dict(source='https://doi.org/10.1155/2018/8946948',sourceSHA=sha(f),Q26FitSHA=sha(D/'Q-26/solver/results.json'),earthFluidAssumption=dict(muPaS=.001,rho=1000.,g=9.81),ranges=rows,interpretation='terrestrial clean sands, conditional converted intrinsic k; no measured Mars liquid permeability')
def digest(q,s):return hashlib.sha256(q.tobytes()+s.tobytes()).hexdigest()
def replay(native,label):
 # The same Q152 original warm-mobile opening and entire actual dynamic
 # path, not imported reported metrics. No Q158 output enters Q152.
 data=json.load(open(D/'Q-152/results.json'));row=next(c for c in data['cases']if c['label']==label);cfg=row['config'];x=q152.load_open(row['source'],row['case'],row['site'],cfg['active'],cfg['warm'])
 q,s,T,I,L=[x[k].copy()for k in('q','s','T','I','L')];e=x['extraE'];jg=x['extraJ'];tag,pore,front,pH,pTag=[np.zeros_like(T)for _ in range(5)];hist=[];arrs={};fall=ev=dep=gross=0.;B0=q152.base.book(q,s,x['z'],x['m'],T,I,L,x['C'],x['fp'],q152.OMEGA,e,jg);terrain=0.
 for n,stage in enumerate(row['series']):
  oldmeta=row['archives'][n+1];oldf=D/'Q-152'/oldmeta['file'];old=np.load(oldf,allow_pickle=False);check_sha=sha(oldf)
  if check_sha!=oldmeta['sha256']:raise ValueError('prior archive integrity')
  q0,s0=q.copy(),s.copy()
  out=q152.step(native,x,q,s,T,I,L,tag,pore,front,pH,pTag,e,jg,cfg['k'],cfg['Pc'],cfg['mode'],cfg['dt'],cfg['fraction'])
  q,s,T,I,L,tag,pore,front,pH,pTag,e,jg,r,meta,info,ar=out
  if digest(q,s)!=stage['qOutSHA'] or digest(q0,s0)!=stage['qInSHA'] or any(not np.array_equal(ar[k],old[k])for k in ar):raise ArithmeticError(('actual Q152 parity',label,n))
  fall+=r['ground']['fineActualIceKg'];ev+=float(np.maximum(ar['contact_dm'],0.).sum());dep+=float(-np.minimum(ar['contact_dm'],0.).sum());gross+=info['grossKg'];terrain+=r['terrainTorque']
  B=q152.base.book(q,s,x['z'],x['m'],T,I,L,x['C'],x['fp'],q152.OMEGA,e,jg);B[1]+=pore.sum(dtype=np.longdouble);res=B-B0;res[3]-=np.longdouble(terrain);rel=np.asarray(abs(res)/np.maximum(1.,abs(B0)),float)
  if max(rel)>2e-11:raise ArithmeticError('actual finite replay book')
  hist.append(dict(step=n,sourceFile=oldmeta['file'],sourceSHA=check_sha,qInSHA=digest(q0,s0),qOutSHA=digest(q,s),trappedKg=float(pore.sum()),mobileKg=float(L.sum()),iceKg=float(I.sum()),cumulativeEvapKg=ev,cumulativeFallKg=fall,cumulativeGrossFaceKg=gross,wholeRelative=rel.tolist(),matchedFullLocalArrays=len(ar),poreTaggedKg=float(pTag.sum()),surfaceTaggedKg=float(tag.sum())))
  arrs.update({f'st{n}_'+k:ar[k]for k in ('pore_dm','pore_frontAfter','pore_poreAfter','route_T1','route_I1','route_L1','route_tag1','fall','contact_dm','pore_poreHAfter','pore_poreTagAfter')})
  print(label,n,'pore',pore.sum(),'mobile',L.sum(),'gross',gross,flush=True)
 arch(P/(label+'-replay.npz'),arrs);return dict(label=label,config=cfg,source=row['source'],sourceSHA=row['sourceSha'],steps=hist,finalTrappedKg=float(pore.sum()),finalMobileKg=float(L.sum()),finalIceKg=float(I.sum()),cumulativeFallKg=fall,cumulativeEvapKg=ev,cumulativeGrossKg=gross,archive=label+'-replay.npz',archiveSHA=sha(P/(label+'-replay.npz')),sourceQ152ResultsSHA=sha(D/'Q-152/results.json'))
def main():
 obs=json.load(open(P/'observations.json'));therm=thermal(obs);sand=terrestrial();native=q152.Native();rows=[]
 try:
  for label in ('slow','fast','limited_contact'):
   rows.append(replay(native,label));(P/'results.json').write_text(json.dumps(dict(observationsSHA=sha(P/'observations.json'),thermalArchiveSHA=sha(P/'thermal-response.npz'),modelSHA=sha(P/'model.py'),thermal=therm,terrestrial=sand,replays=rows),indent=2,allow_nan=False)+'\n')
 finally:native.close()
if __name__=='__main__':main()
