"""Empirical support gate for cloud optical/microphysics, plus finite Q114 local continuation."""
from pathlib import Path
import math,json,sys,importlib.util,hashlib
from types import SimpleNamespace
import numpy as np
from observations import P,D,RI_SHA,SHA,LAM,DENS,RADII,mie,sha,save_npz
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q114=load('q131_q114',D/'Q-114/model.py');q125=load('q131_q125',D/'Q-125/model.py')
Q=q114.q101;g=Q.p.g;rho=917.
O=np.load(P/'measurements.npz');M=O['metadata'];V=O['moments'];E=O['segments'];J=O['opticalBrackets'];B=O['optical']
TN=J[:,0];lo=J[:,1:6];hi=J[:,6:];frac=(843-lo[:,0])/(hi[:,0]-lo[:,0]);ri=lo+frac[:,None]*(hi-lo)
TL=np.arange(TN[0],TN[-1]+.125,.25)
def index_at(T):
 if not math.isfinite(T) or T<TN[0]-1e-10 or T>TN[-1]+1e-10:raise ValueError('Clapp 140–210K direct laboratory bracket only')
 return np.array([np.interp(T,TN,ri[:,i]) for i in [1,3]])
def kappa(T,r):
 n,k=index_at(T);return 3*mie(r,n,k)[0]/(4*rho*r*1e-6)
K=np.array([[kappa(t,r) for t in TL] for r in RADII])
def Ice(q):
 I=q[:,5]-q[:,6]-q[:,7]
 if np.min(I)<-1e-12 or np.max(q[:,7])>1e-12:raise ValueError('water ice only')
 return np.maximum(I,0)
# Deliberate diagnostic sampled bound across laboratory temperatures and r<=4.
CASES=B[B[:,1]<=4];KMIN=float(CASES[:,10].min());KMAX=float(CASES[:,11].max());MAXTAU=float(np.max(M[:,7]+3*M[:,8]));MASS_BOUND=MAXTAU/KMIN
def observed_profiles():
 # 3-point Gauss-Legendre integration of actual linearly interpolated T and k(z).
 # No hidden fill for missing or out-of-lab segments; mass on supported part only.
 x,w=np.polynomial.legendre.leggauss(3);x=(x+1)/2;w=w/2
 rows=[]
 for r0 in M:
  idx=r0[0];A=E[E[:,0]==idx];a=A[:,1:7];b=A[:,7:];dz=b[:,5]-a[:,5]
  T=a[:,1,None]*(1-x)+b[:,1,None]*x;ext=a[:,3,None]*(1-x)+b[:,3,None]*x;weights=dz[:,None]*ext*w
  valid=(np.minimum(a[:,1],b[:,1])>=TN[0])&(np.maximum(a[:,1],b[:,1])<=TN[-1])
  tot=weights.sum();assert tot>0;I=[]
  for k in K:
   # Only evaluated at supported temperatures. All unsupported segments omitted, not clipped.
   I.append(np.sum(weights[valid]/np.interp(T[valid],TL,k)))
  support=float(weights[valid].sum()/tot);rows.append([idx,support,weights[valid].sum(),*I])
 return np.array(rows)
REGIONS=('tropics','southPolar','northPolar','midlat');LIGHT=('day','night','twilight')
def reg(lat):return 0 if abs(lat)<=30 else 1 if lat<=-50 else 2 if lat>=50 else 3
def light(sza):return 0 if sza<85 else 1 if sza>95 else 2
obsRegion=np.array([reg(lat) for lat in M[:,2]]);obsLight=np.array([light(sza) for sza in M[:,4]])
def observed_context(Ls,lat,sza,ps,T,zmean,pcent,tau):
 sel=(obsRegion==reg(lat))&(obsLight==light(sza));A=M[sel];B=V[sel]
 # The context gate is deliberately local and range-only, not a joint posterior or validation.
 if not len(A):return [False]*7,0
 return [bool(A[:,1].min()<=Ls<=A[:,1].max()),bool(np.min(A[:,5]-3*A[:,6])<=ps<=np.max(A[:,5]+3*A[:,6])),bool(np.min(B[:,2]-3*B[:,3])<=T<=np.max(B[:,2]+3*B[:,3])),bool(B[:,5].min()<=zmean<=B[:,5].max()),bool(B[:,6].min()<=pcent<=B[:,6].max()),bool(tau is not None and 0<=tau<=np.max(A[:,7]+3*A[:,8])),True],len(A)
# Actual two-layer cloud geometry is unresolved: this is conditional uniform mass
# mixing/effective radius per layer, not a measured cloud base/centroid.
def diagnose(q,z,xyz,record):
 q1,G=q114.q108.geometry(q[None],np.array([z]));q=q1[0];I=Ice(q);tot=I.sum()
 if tot<=1e-12:return None
 T=G['T'][0];Pb=float(G['Pb'][0]);Pi=float(G['Pi'][0]);h=float(G['h'][0]);scale=G['PiInt'][0]/(g*G['s'][0]);zm=np.array([scale[0]*(1-Pi/(Pb-Pi)*np.log(Pb/Pi)),h+scale[1]])/1000;logpm=np.array([(Pb*np.log(Pb)-Pi*np.log(Pi))/(Pb-Pi)-1,np.log(Pi)-1])
 Tm=float(I@T/tot);Z=float(I@zm/tot);Pcent=float(np.exp(I@logpm/tot))
 t_tau=[];valid=bool(np.all((T[I>0]>=TN[0]-1e-10)&(T[I>0]<=TN[-1]+1e-10)))
 for r in RADII:t_tau.append(float(sum(I[j]*kappa(float(T[j]),r) for j in range(2) if I[j]>0)) if valid else -1.)
 # Explicit comparison to Q120/Q125 4μm/180K SW fixed proxy, not 843/cm.
 tauSW=float(tot*q125.K0*2.5)
 lat=math.degrees(math.asin(float(xyz[2])));ls=record[2];dec=math.asin(math.sin(math.radians(record[4]))*math.sin(math.radians(ls)));lon=-2*math.pi*record[1]/Q.q83.SOL;normal=np.array([math.cos(dec)*math.cos(lon),math.cos(dec)*math.sin(lon),math.sin(dec)]);sza=math.degrees(math.acos(float(np.clip(xyz@normal,-1,1))))
 gate,n=observed_context(ls,lat,sza,Pb,Tm,Z,Pcent,t_tau[4] if valid else None)
 return [tot,*I,*T,Pb,Pi,h,Z,Pcent,Tm,lat,sza,ls,tauSW,tot*KMIN,tot*KMAX,tot/MASS_BOUND,1. if valid else 0.,*t_tau,*[float(v) for v in gate],n]
COL=['iceTotalKgM2','I_lower','I_upper','T_lower','T_upper','PsPa','PiPa','heightInterfaceM','conditionalCloudMeanHeightKm','conditionalCloudGeoPressurePa','conditionalCloudMeanT','lat','sza','Ls','Q125SWtau4um','coldLabProxyMin843','coldLabProxyMax843','massToSampleUpperStressRatio','actualTLabSupported',*[f'actualTtau843r{r}' for r in RADII],'gate_Ls','gate_Ps','gate_T','gate_z','gate_pcent','gate_tau3um','gate_group','groupN']
def forcing(times):
 # Independent record for each exact archived opening/end, near-zero midpoint
 # for diagnostic solar angle; current Q120 actual day300 convention.
 return {float(t):q125.q119.forcing_at(float(t),.001) for t in times}
def audit():
 q120=json.loads((D/'Q-120/results.json').read_text());q125r=json.loads((D/'Q-125/results.json').read_text())
 specs=[]
 for c in q120['cases']:
  name=c['name'];path='Q-120/'+name+'-cumulative.npz'
  specs.extend([(path,'initial_q',0.),(path,'final_q',c['seconds'])])
  for i,t in enumerate(c['sampledSteps']):
   path='Q-120/'+name+f'-stage{i}.npz'
   with np.load(D/path) as f:
    rec=f['record'];specs.extend([(path,'pre_q',float(rec[1]-rec[0]/2)),(path,'post_q',float(rec[1]+rec[0]/2))])
 times=set(t for _,_,t in specs);times.update(float(r['time']) for r in q125r['rows']);times.update(float(r['time']) for r in q125r['cases'] if r['index']==-1)
 forcing_by_time=forcing(times);mesh,z0,*_=Q.inputs();arr=[];sources=[];seen=set()
 def add(path,key,i,j,t,q,z,rec):
  val=diagnose(q,z,mesh.xyz[j],rec)
  if (path,key,t) not in sources:sources.append((path,key,t))
  if val is not None:arr.append([sources.index((path,key,t)),i,j,*val]);return True
  return False
 for path,key,t in specs:
  with np.load(D/path) as f:
   Qarr=f[key];zarr=f['z'] if 'z' in f else z0;assert len(Qarr)==320 and np.max(abs(zarr-z0))<1e-12
   for j,q in enumerate(Qarr):add(path,key,j,j,t,q,float(zarr[j]),forcing_by_time[t])
 for row in q125r['rows']:
  path=row['path'];key=row['key'];i=row['index'];j=row['id'];t=row['time']
  with np.load(D/path) as f:add(path,key,i,j,t,f[key][i],float(f['z'][i]),forcing_by_time[t])
 for row in q125r['cases']:
  if row['index']!=-1:continue
  path=row['path'];j=row['id'];t=row['time']
  with np.load(D/path) as f:add(path,'q',-1,j,t,f['q'],row['z'],f['forcing'])
 return sources,np.array(arr)
def localmesh(mesh,j):return SimpleNamespace(n=1,xyz=mesh.xyz[j:j+1],area=mesh.area[j:j+1],radius=mesh.radius,l=np.zeros(0,dtype=int))
FLOW=['fallMass','ice_settled','evaporated','deposited','ASR','OLR']
def local_run(q,s,z,m,records,r,fall=True):
 q=q.copy();s=s.copy();q0=q.copy();s0=s.copy();B0=q114.book(q,s,z,m,q114.OMEGA)[2];flows=np.zeros(len(FLOW));rows=[];qseq=[q.copy()];sseq=[s.copy()]
 for rec in records:
  q,s,L,_=q114.step(q,s,z,m,rec,r=r,fall=fall,settle=fall,horizontal=False)
  F=np.array([float(L[k][0]) for k in FLOW]);flows+=F;B1=q114.book(q,s,z,m,q114.OMEGA)[2];d=B1-B0;d[:,2]-=flows[-2]-flows[-1]
  assert np.max(abs(d[:,:2]))<1e-8 and np.max(abs(d[:,2]))<1e-3 and np.max(abs(d[:,3]))<.03
  rows.append([*rec,*F,*Ice(q[0]),*q114.q108.geometry(q,z)[1]['T'][0],*d[0]]);qseq.append(q.copy());sseq.append(s.copy())
 return q,s,flows,np.asarray(rows),np.asarray(qseq),np.asarray(sseq)
def sensitivity():
 mesh,z,*_=Q.inputs();path='Q-120/seeded10800_dt100-cumulative.npz';F=np.load(D/path);positive=np.flatnonzero(F['final_species'][:,:,2].sum(1)>0)
 # Explicitly predeclared min/max positive opening amount from existing endpoint only.
 I=F['final_species'][:,:,2].sum(1);ids=[int(positive[np.argmin(I[positive])]),int(positive[np.argmax(I[positive])])]
 cases=[];arrays={}
 for j in ids:
  mm=localmesh(mesh,j);q=F['final_q'][j:j+1];s=F['final_s'][j:j+1];z1=z[j:j+1]
  for r,fall,dt in [(1.5e-6,True,100.),(3e-6,True,100.),(35e-6,True,100.),(3e-6,False,100.),(3e-6,True,50.)]:
   rec=Q.q83.forcing(14400.,dt)[int(10800/dt):]
   label=f'cell{j}-r{r*1e6:g}-dt{dt:g}-fall{int(fall)}'
   try:
    R,S,H,A,Qseq,Sseq=local_run(q,s,z1,mm,rec,r,fall)
   except (ValueError,RuntimeError,ArithmeticError) as e:
    cases.append(dict(label=label,j=j,r=r,fall=fall,dt=dt,status='rejected',reason=str(e)));continue
   case=dict(label=label,j=j,r=r,fall=fall,dt=dt,status='complete',initialIce=Ice(q[0]).tolist(),finalIce=Ice(R[0]).tolist(),flows=dict(zip(FLOW,H.tolist())),initialWater=float(q[0,:,5].sum()+s[0,0]),finalWater=float(R[0,:,5].sum()+S[0,0]),initialT=q114.q108.geometry(q,z1)[1]['T'][0].tolist(),finalT=q114.q108.geometry(R,z1)[1]['T'][0].tolist(),maxResidual=np.max(abs(A[:,-4:]),axis=0).tolist())
   case['archive']=save_npz(P/(label+'.npz'),q=Qseq,s=Sseq,rows=A,z=z1);cases.append(case);print(label,case['finalIce'],case['flows']['fallMass'],flush=True)
 # Actual existing Q120 archived local prefix parity: same 3µm, 100s.
 p='Q-120/seeded10800_dt100-stage4.npz';f=np.load(D/p);j=ids[1];m=localmesh(mesh,j);q=f['pre_q'][j:j+1];s=f['pre_s'][j:j+1]
 R,S,H,A,*_=local_run(q,s,z[j:j+1],m,[f['record'].tolist()],3e-6,True)
 parity=max(float(np.max(abs(R[0]-f['qlocal'][j]))),float(np.max(abs(S[0]-f['post_s'][j]))));assert parity<1e-6
 return path,cases,dict(path=p,j=j,error=parity)
def main():
 masses=observed_profiles();src,rows=audit();assert rows.shape[1]==3+len(COL)
 a=save_npz(P/'diagnosis.npz',modelRows=rows,observedMass=masses,temperatureGrid=TL,kappaGrid=K)
 pp,case,par=sensitivity();sources=sorted(set(x[0] for x in src)|{pp,par['path'],'Q-114/model.py','Q-107/model.py','Q-108/model.py','Q-120/results.json','Q-125/results.json','Q-15/clouds/mcs.json.gz'})
 out=dict(scope='Strict modern observation bracket versus actual conditional archives. No microphysics calibration or IX.',rows=len(rows),columns=COL,sourceRows=src,sourceSha={q:sha(D/q) for q in sources},obsSha=sha(P/'measurements.npz'),obs_raw_sha=SHA,ri_raw_sha=RI_SHA,diagArchive=a,observationalSample=dict(n=len(M),tauMin=float(M[:,7].min()),tauMax=float(M[:,7].max()),tauMax3sigma=MAXTAU,massStressBound=MASS_BOUND,sampleKappaMin=KMIN,sampleKappaMax=KMAX,temperatureRange=[float(V[:,2].min()),float(V[:,2].max())],altitudeMeanRangeKm=[float(V[:,5].min()),float(V[:,5].max())]),cases=case,prefixParity=par,modelSha=sha(Path(__file__)))
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('rows',len(rows),'iceKgM2 range',rows[:,3].min(),rows[:,3].max(),'cases',len(case),'parity',par,flush=True)
if __name__=='__main__':main()
