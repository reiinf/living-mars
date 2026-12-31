"""Independent Q45/Q126 scalar replay, finite-volume heat/phase/TOA book.
Does not invoke Q164 diffusion or new step implementation."""
from pathlib import Path
import numpy as np,json,hashlib,math,sys
# Import module only to share exact original library instances and raw source
# reference; new thermal operator/step/forcing never called by verifier.
import model as lib
P=Path(__file__).resolve().parent;D=P.parent
c=lib.coupled;q122=lib.q122;q116=lib.q116;p=c.p;G,CS,CD,O=c.G,c.CS,c.CD,c.OMEGA;ground=c.ground
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
cnt=0
def check(a):
 global cnt
 cnt+=np.size(a);assert np.all(a)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
def independent_book(q,s,z,m):
 # Sum the two-layer hydrostatic energy includes opposite interface work
 # terms cancelling exactly. Independent absolute axial density.
 ld=np.longdouble;q=q.astype(ld);s=s.astype(ld);z=z.astype(ld);A=m.area.astype(ld);xyz=m.xyz.astype(ld)
 dry=(q[:,:,0]-q[:,:,5]).sum(axis=1);water=q[:,:,5].sum(axis=1)+s[:,0];mass=q[:,:,0].sum(axis=1)+s[:,0];E=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+ld(G)*z*mass
 j=ld(O)*ld(m.radius)**2*(xyz[:,0]**2+xyz[:,1]**2)*mass+ld(m.radius)*(xyz[:,0]*q[:,:,2].sum(axis=1)-xyz[:,1]*q[:,:,1].sum(axis=1))+s[:,3]
 return np.array([A@dry,A@water,A@E,A@j],dtype=ld)
def orbital(day,rec,xyz):
 h,t,Ls,Sn,OB=rec;M=2*math.pi*((day+t/86400)/686.98%1);e=.0934;lo=0.;hi=2*math.pi
 for _ in range(70):
  E=(lo+hi)/2
  if E-e*math.sin(E)<M:lo=E
  else:hi=E
 E=(lo+hi)/2;nu=math.atan2(math.sqrt(1-e*e)*math.sin(E),math.cos(E)-e);ls=(math.degrees(nu)+251)%360;sn=586.2/(1-e*math.cos(E))**2;near([Ls,Sn,OB],[ls,sn,25.19],atol=1e-9)
 de=math.asin(math.sin(math.radians(OB))*math.sin(math.radians(Ls)));lat=np.arcsin(xyz[:,2]);lon=np.arctan2(xyz[:,1],xyz[:,0]);return h*Sn*np.maximum(0.,np.sin(lat)*math.sin(de)+np.cos(lat)*math.cos(de)*np.cos(lon+2*np.pi*t/88775.))
def main():
 files=sorted(P.glob('results-*.json'));data=[json.load(open(f))for f in files];rows={}
 for d in data:
  check(d['modelSHA']==sha(P/'model.py'));check(d['TESsha']==sha(D/'Q-158/observations.json'));check('incomplete measured mask'in d['maskRefusal'])
  for r in d['cases']:rows[r['label']]=r
 # combine actual runs; groups have disjoint labels.
 expected={'warm_legacy','warm_day','warm_night','cold_legacy','cold_day','valles_legacy','valles_day','pore_retained_legacy','pore_retained_day','warm_day_refined','warm_day_cvlow'}
 check(set(rows)==expected);metrics={};tes=json.load(open(D/'Q-158/observations.json'))['footprints'];arch={}
 for label,r in rows.items():
  f=P/r['archive']['file'];check(f.stat().st_size==r['archive']['bytes']);check(f.stat().st_size<800000);check(sha(f)==r['archive']['sha256']);a=np.load(f,allow_pickle=False);arch[label]=a;source=r['source'];site=r['site'];fp=q116.footprint(site,shift=(2,-2)if site=='hellas'else(0,0));A=fp['A'].ravel();z=fp['z'].ravel();xyz=q122.fineXYZ(fp).reshape(-1,3)
  m=lib.SimpleNamespace(n=len(A),area=A,xyz=xyz,radius=fp['m'].radius)
  check(a['A']==A);check(a['z']==z);check(a['xyz']==xyz);check(r['parent']==fp['parent'])
  if source=='fast_retained':
   oldf=D/'Q-152/fast-step5.npz';old=np.load(oldf);qG=old['globalQ1'];T,I,L=[old[k]for k in('route_T1','route_I1','route_L1')];other=np.load(D/'Q-149/warm_mobile-opening.npz');check(a['bank']==other['bank']);check(a['bank0']==other['bank0']);near(r['openingInactiveWaterKg'],old['pore_poreAfter'].sum(),atol=1e-8)
  else:
   oldf=D/'Q-149'/(source+'-opening.npz');old=np.load(oldf);qG=old['q0'];T,I,L=[old[k]for k in('T0','I0','L0')];check(a['bank']==old['bank']);check(a['bank0']==old['bank0']);near(r['openingInactiveWaterKg'],(old['inactiveI']+old['inactiveL']).sum(),atol=1e-7)
  check(sha(oldf)==r['sourceSHA']);check(a['origParentQ']==qG[fp['parent']])
  q0,s0,td0=a['qInitial'],a['sInitial'],a['tdInitial'];check(q0[:,:,0]==qG[fp['parent'],:,0]);check(q0[:,:,4]==qG[fp['parent'],:,4]);check(q0[:,:,5]==qG[fp['parent'],:,5])
  near(np.linalg.norm(q0[:,:,1:4],axis=2),np.linalg.norm(qG[fp['parent'],:,1:4],axis=1)[None,:],rtol=1e-13,atol=1e-10)
  near(np.sum(q0[:,:,1:4]*xyz[:,None,:],axis=2),0.,atol=1e-9)
  ts,td,l=ground.surface_decode(s0,p,CS,CD);near(ts,T.ravel(),atol=2e-10);near(l*A,L.ravel(),atol=1e-6);near((s0[:,0]-l)*A,I.ravel(),atol=1e-6);near(td,td0[:,0],atol=1e-11);near(td0,r['openingDeepT'],atol=1e-11)
  near(a['Cdeep'].sum(),CD);near(td0@a['Cdeep'],s0[:,2],atol=1e-8);near(a['dz']*r['Cv'],np.r_[CS,a['Cdeep']],rtol=1e-14)
  if r['mode']=='legacy':near(a['K'],c.q95.COND);check(len(a['Cdeep'])==1)
  else:
   x=next(k for k in tes if k['region']==site);Iobs=np.array(x[r['mode']+'_conditionalMeanByCell']).ravel();mask=np.array(x[r['mode']+'_validAreaFractionByCell']).ravel()
   check(mask>=1-1e-12);near(mask,a['validMask']);near(Iobs,a['TI']);near(a['lambda_'],Iobs**2/r['Cv'],rtol=1e-14);near(a['K'],a['lambda_'][:,None]/(.5*(a['dz'][:-1]+a['dz'][1:]))[None,:],rtol=1e-14)
  B0=independent_book(q0,s0,z,m);near(B0,a['local0'],rtol=3e-15,atol=.25);near(B0+a['outside'],a['whole0'],rtol=3e-15,atol=.25);near(B0[1]+a['outside'][1]+a['bank'].astype(np.longdouble).sum(),a['bank0'].astype(np.longdouble).sum(),atol=.25)
  maxHeat=0.;maxBook=0.;replays=0;C=a['Cdeep'];K=a['K']
  for n in a['sampleIndex']:
   x={k[len(f'stage{n}_'):]:a[k]for k in a.files if k.startswith(f'stage{n}_')};rec=x['record'];dt=rec[0]
   near(x['rad_incident'],orbital(r['orbitDay'],rec,xyz),rtol=2e-13,atol=1e-6)
   # Actual original Q114 vertical, original SCALAR Q126 radiation, original
   # Q45 ground native replay. Independent of new thermal step.
   qm,_,_=c.vertical_mix(x['q0'],z,m,dt,1000.,O,p);qf,_,_=c.vertical_fall(qm,z,m,dt,3e-6,O,True,p);check(qm==x['q_mix']);check(qf==x['q_fall'])
   qr,sr,led,fr=lib.batch.ORIG(qf,x['s0'],z,m,rec,O,r['radiation'],p)
   near(qr,x['q_rad'],rtol=1e-13,atol=1e-7);near(sr,x['s_rad'],rtol=1e-13,atol=1e-7)
   for key,name in [('layerHeat','rad_layer'),('surfaceHeat','rad_surface'),('conductive','rad_old_conductive'),('ASR','rad_ASR'),('OLR','rad_OLR'),('incident','rad_incident'),('sensible','rad_sensible')]:near(fr[key],x[name],rtol=1e-12,atol=1e-7)
   near(x['ext'],x['rad_surface']+x['rad_old_conductive'],atol=1e-9)
   sn=x['s_pre_ground'];Tdnew=x['td1'];Tsurf,_,Lsurf=ground.surface_decode(sn,p,CS,CD)
   if r['mode']=='legacy':
    check(sn==x['s_rad']);near(x['flux'][:,0],x['rad_old_conductive'],atol=0.);near(Tdnew[:,0],sn[:,2]/CD)
   else:
    # independent finite-volume equations at new time; no call diffuse.
    flux=dt*K*(np.column_stack((Tsurf,Tdnew[:,:-1]))-Tdnew)
    near(flux,x['flux'],rtol=1e-10,atol=1e-5)
    lhs=C[None,:]*(Tdnew-x['td0']);rhs=x['flux']-np.column_stack((x['flux'][:,1:],np.zeros(len(A))))
    near(lhs,rhs,rtol=1e-9,atol=1e-5);near(sn[:,1]-x['s0'][:,1],x['ext']-x['flux'][:,0],atol=1e-7);near(sn[:,2],Tdnew@C,atol=1e-8)
    maxHeat=max(maxHeat,float(np.max(abs(lhs-rhs))))
   qn,sg,lg,fg=c.ground_exchange(x['q_rad'],sn,z,m,dt,3e-7,3e-6,True,O,p);check(qn==x['q1']);check(sg==x['s1']);near(fg['ice_settled'],x['ground_ice']);near(fg['evaporated'],x['ground_evap']);near(fg['deposited'],x['ground_dep']);near(fg['groundAngular'],x['ground_angular'])
   Ts,_,L=ground.surface_decode(sg,p,CS,CD);near(Ts,x['T1'],atol=1e-10);near(L,x['L1'],atol=1e-10)
   b0=independent_book(x['q0'],x['s0'],z,m);b1=independent_book(qn,sg,z,m);de=b1-b0;de[2]-=A.astype(np.longdouble)@(x['rad_ASR']-x['rad_OLR']).astype(np.longdouble);rel=float(np.max(abs(de)/np.maximum(1.,abs(b0))));check(rel<3e-11);maxBook=max(maxBook,rel);replays+=1
  qf,sf,tdf=a['qFinal'],a['sFinal'],a['tdFinal'];Bf=independent_book(qf,sf,z,m);target=B0.copy();target[2]+=r['netTOAJ'];rel=float(np.max(abs(Bf-target)/np.maximum(1.,abs(B0))));check(rel<3e-10);near(Bf[1]+a['outside'][1]+a['bank'].astype(np.longdouble).sum(),a['bank0'].astype(np.longdouble).sum(),atol=.3)
  t,deep,L=ground.surface_decode(sf,p,CS,CD);near(A@L,r['finalFineLiquidKg'],atol=1e-7);near(A@(sf[:,0]-L),r['finalFineIceKg'],atol=1e-7);near(A@sf[:,0],r['openingFineWaterKg']+r['cumulativeIceSettledKg']-r['cumulativeEvapKg']+r['cumulativeVapourDepKg'],atol=1e-5)
  hist=a['history'];check(len(hist)==r['acceptedSteps']);check(np.all(np.diff(hist[:,0])>0.))
  if len(hist):
   near(hist[-1,0],r['acceptedSeconds']);near(hist[-1,5],r['finalFineLiquidKg']);near(hist[-1,6],r['finalFineIceKg']);near(hist[-1,9],r['netTOAJ'])
  check(r['acceptedSeconds']<=r['requestedSeconds'])
  if r['failure']:check(r['failure']['inputUnchanged'])
  metrics[label]=dict(sampledActualScalarReplays=replays,maxLayerFluxResidualJm2=maxHeat,maxSampleBookRelative=maxBook,finalBookRelative=rel,acceptedSeconds=r['acceptedSeconds'],finalLiquidKg=r['finalFineLiquidKg'],evapKg=r['cumulativeEvapKg'])
 for pair in [('warm_legacy','warm_day'),('warm_legacy','warm_night'),('cold_legacy','cold_day'),('valles_legacy','valles_day'),('pore_retained_legacy','pore_retained_day'),('warm_day','warm_day_cvlow'),('warm_day','warm_day_refined')]:
  a,b=[arch[k]for k in pair];check(a['qInitial']==b['qInitial']);check(a['sInitial']==b['sInitial']);near(a['local0'],b['local0'],atol=0.)
 a,b=arch['warm_day'],arch['warm_day_cvlow'];near(a['K'],b['K'],rtol=2e-15);check(np.any(a['dz']!=b['dz']))
 # Report first common prefix of different Cv with exactly same preserved
 # heat capacities; no false independent thermal law.
 h1,h2=a['history'],b['history'];N=min(len(h1),len(h2));near(h1[:N,0],h2[:N,0]);near(h1[:N,2:7],h2[:N,2:7],rtol=1e-9,atol=1e-5)
 out=dict(passed=True,checks=cnt,cases=metrics,maxCvInvariantPrefixDelta=float(np.max(abs(h1[:N,2:7]-h2[:N,2:7]))))
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('PASS',cnt)
if __name__=='__main__':main()
