"""Independent Q152 source/volume/enthalpy, original Q164 thermal/atmosphere
replay, actual Q51 inverse and implicit pore/soil interface equation audit.
No call to Q170 allocation, pore_phase, heat_pair or step."""
from pathlib import Path
import numpy as np,json,hashlib,math
import model as lib
P=Path(__file__).resolve().parent;D=P.parent
q164=lib.q164;q122=lib.q122;q116=lib.q116;q51=lib.q51;c=lib.coupled;ground=c.ground;p=c.p;G,CS,CD,O=c.G,c.CS,c.CD,c.OMEGA;RI,RL=917.,1000.;TM=float(q51.TICE[-1]);HI=float(q51.HICE[-1]);HL=float(q51.HLIQ[0]);PREF=611.657
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
cnt=0
def check(a):
 global cnt
 cnt+=np.size(a);assert np.all(a)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
def phase(W,H,loading,cap):
 # independent partition from Q51 exact H interval plus declared work.
 t=np.zeros_like(W);ice=np.zeros_like(W);liq=np.zeros_like(W);work=np.zeros_like(W);thermal=np.zeros_like(W);volume=np.zeros_like(W);vapor=np.zeros_like(W)
 for i,k in np.ndindex(W.shape):
  if W[i,k]==0.:near(H[i,k],0.,atol=1e-10);continue
  h=float(H[i,k]/W[i,k]);a=HI+loading[i];b=HL
  if h<a:
   t[i,k]=np.interp(h-loading[i],q51.HICE,q51.TICE);ice[i,k]=W[i,k]
  elif h>b:
   t[i,k]=np.interp(h,q51.HLIQ,q51.TLIQ);liq[i,k]=W[i,k]
  else:
   t[i,k]=TM;ice[i,k]=W[i,k]*(b-h)/(b-a);liq[i,k]=W[i,k]-ice[i,k]
  thermal[i,k]=ice[i,k]*np.interp(t[i,k],q51.TICE,q51.HICE)+liq[i,k]*np.interp(t[i,k],q51.TLIQ,q51.HLIQ);work[i,k]=ice[i,k]*loading[i]
  volume[i,k]=ice[i,k]/RI+liq[i,k]/RL;check(volume[i,k]<=cap[i,k]+1e-12);check(155<=t[i,k]<=310)
  vapor[i,k]=ground.psat(t[i,k])*max(0.,cap[i,k]-volume[i,k])/(p.Rv*t[i,k])
 near(thermal+work,H,rtol=2e-15,atol=1e-7)
 return t,ice,liq,thermal,work,volume,vapor
def book(q,s,z,xyz,A,radius,H,poreW,poreRF2):
 ld=np.longdouble;q=q.astype(ld);s=s.astype(ld);z=z.astype(ld);xyz=xyz.astype(ld);A=A.astype(ld);mass=q[:,:,0].sum(axis=1)+s[:,0];D=(q[:,:,0]-q[:,:,5]).sum(axis=1);W=q[:,:,5].sum(axis=1)+s[:,0]+poreW.sum(axis=1);E=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+ld(G)*z*mass+H.sum(axis=1);J=ld(O)*ld(radius)**2*(xyz[:,0]**2+xyz[:,1]**2)*mass+ld(radius)*(xyz[:,0]*q[:,:,2].sum(axis=1)-xyz[:,1]*q[:,:,1].sum(axis=1))+s[:,3]+ld(O)*poreRF2*poreW.sum(axis=1)
 return np.array([A@D,A@W,A@E,A@J],dtype=ld)
def main():
 rows={}
 for f in sorted(P.glob('results-*.json')):
  d=json.load(open(f));check(d['modelSHA']==sha(P/'model.py'));check(d['TESsha']==sha(D/'Q-158/observations.json'))
  for r in d['cases']:rows[r['label']]=r
 check(set(rows)=={'fast_inactive','fast_day','fast_night','fast_weak','slow_inactive','slow_day','limited_day','fast_refined'});metrics={};tes=next(x for x in json.load(open(D/'Q-158/observations.json'))['footprints']if x['region']=='hellas');archives={}
 for label,r in rows.items():
  af=P/r['archive']['file'];check(sha(af)==r['archive']['sha256']);check(af.stat().st_size==r['archive']['bytes']);check(af.stat().st_size<800000);a=np.load(af,allow_pickle=False);archives[label]=a
  src=D/'Q-152'/r['sourceFile'];check(sha(src)==r['sourceSHA']);check(sha(D/'Q-152/results.json')==r['sourceQ152SHA']);old=np.load(src);rr=next(x for x in json.load(open(D/'Q-152/results.json'))['cases']if x['label']==r['source']);check(rr['config']['k']==r['kHydraulic']);check(rr['config']['fraction']==r['fraction']);check(rr['config']['Pc']==r['Pc'])
  fp=q116.footprint('hellas',shift=(2,-2));A=fp['A'].ravel();z=fp['z'].ravel();xyz=q122.fineXYZ(fp).reshape(-1,3);R=fp['m'].radius;RF2=R**2*np.sum(xyz[:,:2]**2,axis=1);m=lib.q164.SimpleNamespace(n=len(A),area=A,xyz=xyz,radius=R)
  check(a['A']==A);check(a['z']==z);check(a['xyz']==xyz);check(a['poreRF2']==RF2);check(a['origParentQ']==old['globalQ1'][fp['parent']])
  parentq=old['globalQ1'][fp['parent']];check(a['qInitial'][:,:,0]==parentq[:,0]);check(a['qInitial'][:,:,4]==parentq[:,4]);check(a['qInitial'][:,:,5]==parentq[:,5])
  Ts,TD,Ls=ground.surface_decode(a['sInitial'],p,CS,CD);near(Ts,old['route_T1'].ravel(),atol=2e-10);near(Ls*A,old['route_L1'].ravel(),atol=1e-6);near((a['sInitial'][:,0]-Ls)*A,old['route_I1'].ravel(),atol=1e-6)
  M=old['pore_poreAfter'].ravel();PH=old['pore_poreHAfter'].ravel();front=old['pore_frontAfter'].ravel();tag=old['pore_poreTagAfter'].ravel();check(M==a['poreOriginalMass']);check(PH==a['poreOriginalH']);check(front==a['poreFront']);check(tag==a['poreOriginalTag'])
  frac=r['fraction'];near(M,A*frac*.25*RL*front,atol=1e-6);edges=np.r_[0,np.cumsum(a['dz'])];over=np.zeros_like(a['poreOverlap'])
  for i,k in np.ndindex(over.shape):over[i,k]=max(0.,min(front[i],edges[k+1])-edges[k])
  near(over,a['poreOverlap']);Wt=M[:,None]/A[:,None]*over/front[:,None];Ht=PH[:,None]/A[:,None]*over/front[:,None];near(Wt,a['poreW'],atol=1e-14);near(Ht,a['HInitial'],atol=1e-8);near(np.sum(A[:,None]*Wt,axis=1),M,atol=1e-7);near(np.sum(A[:,None]*Ht,axis=1),PH,atol=1e-3)
  cap=frac*r['phi']*over;near(cap,a['poreCapacityVolume']);near(a['poreTag'],tag[:,None]/A[:,None]*over/front[:,None],atol=1e-12)
  mask=np.array(tes[r['mode']+'_validAreaFractionByCell']).ravel();check(mask>=1-1e-12);near(mask,a['validMask']);near(a['TI'],np.array(tes[r['mode']+'_conditionalMeanByCell']).ravel());near(a['lambda_'],a['TI']**2/1.008e6,atol=1e-15)
  Kp=r['factor']*a['lambda_'][:,None]*frac*over/a['dz'][None,:]/(.5*a['dz'][None,:]);near(Kp,a['poreConductance'],rtol=1e-14);Pload=G*a['qInitial'][:,:,0].sum(axis=1);near(Pload,a['poreLoadP'],atol=1e-8);load=(Pload-PREF)*(1/RI-1/RL);near(load,a['poreLoad'],atol=1e-12)
  T,I,L,Hth,work,vol,vap=phase(Wt,Ht,load,cap);near(T,a['poreInitialT'],atol=1e-10);check(I==0.);near(L,a['poreInitialL'],atol=1e-12);near(vol,a['poreInitialVolume'],atol=1e-12);near(vap,a['poreInitialVapourCapacity'],atol=1e-12)
  B0=book(a['qInitial'],a['sInitial'],z,xyz,A,R,Ht,Wt,RF2);near(B0,a['activeBook0'],rtol=3e-15,atol=.25);near(B0+a['outsideActive'],old['book'],rtol=3e-15,atol=.25)
  near(B0[1]+a['outsideActive'][1]+a['bank'].astype(np.longdouble).sum(),a['bank0'].astype(np.longdouble).sum(),atol=.25)
  # Q164 actual original local operator before each sampled pore exchange.
  # Build only the required native input x; no Q170 step or allocation called.
  x=dict(m=m,z=z,K=a['K'],Cdeep=a['Cdeep'],mode=r['mode'])
  maxPair=0.;maxInterface=0.;maxBook=0.;replays=0
  for n in a['sampleIndex']:
   st={k[len(f'stage{n}_'):]:a[k]for k in a.files if k.startswith(f'stage{n}_')};rec=st['record'];dt=rec[0]
   q1,s1,td1,stat,orig=q164.step(st['q0'],st['s0'],st['td0'],x,rec,True)
   check(q1==st['q1']);check(s1==st['s1']);check(td1==st['td1']);near(stat['toa'],np.sum(A*(st['rad_ASR']-st['rad_OLR'])),rtol=1e-12)
   oldH=st['poreH0'];newH=st['poreH1'];Tp0,Ip0,Lp0,_,_,_,_=phase(Wt,oldH,load,cap);Tp,Ip,Lp,Htherm,wp,volp,vapp=phase(Wt,newH,load,cap)
   for key,val in [('poreT',Tp),('poreI',Ip),('poreL',Lp),('poreThermalH',Htherm),('poreMechanicalWork',wp),('poreVolume',volp),('poreVapourCapacity',vapp)]:near(st[key],val,rtol=5e-14,atol=1e-7)
   Q=st['poreFlux'];near(newH-oldH,-Q,atol=1e-7)
   sn=st['postPoreS'];tdn=st['postPoreTd'];Ts0,_,Ls0=ground.surface_decode(s1,p,CS,CD);Tsn,_,Lsn=ground.surface_decode(sn,p,CS,CD)
   soil0=np.column_stack((Ts0,td1));soil1=np.column_stack((Tsn,tdn));E0=np.column_stack((s1[:,1],td1*a['Cdeep'][None,:]));E1=np.column_stack((sn[:,1],tdn*a['Cdeep'][None,:]))
   near(E1-E0,Q,atol=2e-7);near(Q,dt*Kp*(Tp-soil1),atol=2e-6);check(np.all(Q*(Tp0-soil0)>=-1e-8));check(sn[:,0]==s1[:,0]);check(sn[:,3]==s1[:,3]);near(sn[:,2],tdn@a['Cdeep'],atol=1e-8);near(Tsn,st['postPoreT'],atol=1e-11);near(Lsn,st['postPoreL'],atol=1e-11)
   maxPair=max(maxPair,float(np.max(abs((E1-E0)+(newH-oldH)))));maxInterface=max(maxInterface,float(np.max(abs(Q-dt*Kp*(Tp-soil1)))))
   Bbefore=book(st['q0'],st['s0'],z,xyz,A,R,oldH,Wt,RF2);Bafter=book(q1,sn,z,xyz,A,R,newH,Wt,RF2);Bafter[2]-=np.sum(A.astype(np.longdouble)*(st['rad_ASR']-st['rad_OLR']).astype(np.longdouble));rel=float(np.max(abs(Bafter-Bbefore)/np.maximum(1.,abs(Bbefore))));check(rel<3e-11);maxBook=max(maxBook,rel);replays+=1
  H=a['HFinal'];T,I,L,Hth,work,vol,vap=phase(Wt,H,load,cap)
  for key,val in [('poreFinalT',T),('poreFinalI',I),('poreFinalL',L),('poreFinalWork',work),('poreFinalVolume',vol),('poreFinalVapourCapacity',vap)]:near(a[key],val,rtol=5e-14,atol=1e-7)
  near(np.sum(A[:,None]*I),r['finalPoreIceKg'],atol=1e-7);near(np.sum(A[:,None]*L),r['finalPoreLiquidKg'],atol=1e-7);near(np.sum(A[:,None]*(I+L)),r['openingPoreWaterKg'],atol=1e-7)
  near(np.sum(A[:,None]*(H-Ht),dtype=np.longdouble),-r['cumulativePositivePoreToSoilHeatJ']-r['cumulativeNegativePoreToSoilHeatJ'],atol=.1)
  B1=book(a['qFinal'],a['sFinal'],z,xyz,A,R,H,Wt,RF2);target=B0.copy();target[2]+=r['netTOAJ'];rel=float(np.max(abs(B1-target)/np.maximum(1.,abs(B0))));check(rel<3e-10);near(B1[1]+a['outsideActive'][1]+a['bank'].astype(np.longdouble).sum(),a['bank0'].astype(np.longdouble).sum(),atol=.3)
  _,_,l=ground.surface_decode(a['sFinal'],p,CS,CD);near(A@l,r['finalSurfaceLiquidKg'],atol=1e-7);near(A@(a['sFinal'][:,0]-l),r['finalSurfaceIceKg'],atol=1e-7)
  hist=a['history'];check(len(hist)==r['acceptedSteps']);check(np.all(np.diff(hist[:,0])>0.));near(hist[-1,0],r['acceptedSeconds']);near(hist[-1,8],r['finalPoreLiquidKg'],atol=1e-7);near(hist[-1,9],r['finalPoreIceKg'],atol=1e-7)
  check(r['acceptedSeconds']<=r['seconds'])
  if r['failure']:check(r['failure']['inputUnchanged'])
  metrics[label]=dict(actualQ164SampleReplays=replays,maxPairResidualJm2=maxPair,maxInterfaceResidualJm2=maxInterface,maxSampleBookRelative=maxBook,finalBookRelative=rel,finalPoreIceKg=r['finalPoreIceKg'],finalPoreLiquidKg=r['finalPoreLiquidKg'])
 # Exact off parity with actual Q164 full trajectory, not calculated from
 # copied outputs as inputs. Same original Q164 sampled states.
 old=np.load(D/'Q-164/pore_retained_day.npz');off=archives['fast_inactive'];check(off['qFinal']==old['qFinal']);check(off['sFinal']==old['sFinal']);check(off['tdFinal']==old['tdFinal'])
 near(off['HInitial'],off['HFinal'],atol=0.);check(rows['fast_inactive']['finalPoreIceKg']==0.)
 for aa,bb in [('fast_inactive','fast_day'),('fast_inactive','fast_night'),('fast_inactive','fast_weak'),('slow_inactive','slow_day')]:
  a,b=archives[aa],archives[bb]
  for k in ('qInitial','sInitial','tdInitial','poreW','HInitial'):check(a[k]==b[k])
 check(rows['fast_day']['finalPoreIceKg']>0.);check(rows['fast_night']['finalPoreIceKg']>0.);check(rows['slow_day']['finalPoreIceKg']>0.)
 # Thaw conditional closed pair, volume and vapor rejection diagnostics.
 cc=json.load(open(P/'controls.json'));tx=cc['thaw'];near(tx['actualPairSoilH']+tx['actualPairPoreH'],tx['openingReallocatedSoilH']+tx['openingReallocatedPoreH'],atol=1e-8);e=tx['openingReallocatedSoilH'];h=tx['openingReallocatedPoreH'];W=tx['W'];F=tx['F'];load=tx['load'];K=tx['K'];T0=tx['openingReallocatedSoilT']
 near(tx['openingReallocatedPoreH'],W*(HI+load),atol=1e-7)
 for row in tx['series']:
  E=row['soilH'];H=row['poreH'];Q=row['Q'];near(E-e,Q,atol=1e-8);near(H-h,-Q,atol=1e-8);near(Q,1200*K*(row['poreT']-row['soilT']),atol=1e-7);near(row['poreI']+row['poreL'],W,atol=1e-12)
  near(H,row['poreI']*(HI+load)+row['poreL']*HL,atol=1e-7);near(E,CS*row['soilT']+F*ground.hs(row['soilT'],'liquid',p),atol=1e-7);e,h=E,H
 check(tx['series'][-1]['poreL']>0.);check('unsupported pore vapor'in cc['failures'][0]['error']);check('ice expansion'in cc['failures'][1]['error'])
 # Recompute actual capacity vs fully frozen volume, not trusting error text.
 fast=archives['fast_day'];ov=fast['poreOverlap'];W=fast['poreW'];fr=rows['fast_day']['fraction'];check(np.any(W/RI>.26*fr*ov+1e-12))
 (P/'verification.json').write_text(json.dumps(dict(passed=True,checks=cnt,cases=metrics,exactInactiveQ164Parity=True,closedConditionalThawKgM2=tx['series'][-1]['poreL']),indent=2,allow_nan=False)+'\n');print('PASS',cnt)
if __name__=='__main__':main()
