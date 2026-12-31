"""Independent archive ledger from original Q207 banks, no phase solver import."""
from pathlib import Path
import hashlib,math,json,sys
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;count=0;worst={}
def ck(x):
 global count
 x=np.asarray(x);count+=x.size;assert np.all(x)
def near(a,b,tol,scale=1.e-300,label='other'):
 a,b=np.asarray(a),np.asarray(b);r=abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst[label]=max(worst.get(label,0.),float(r.max(initial=0)));ck(r<=tol)
def fs(x):return math.fsum(np.asarray(x).reshape(-1))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def check(f):
 r=json.loads(f.read_text());macro,cell,h=r['macro'],r['cell'],r['h'];opening=D/'Q-207'/r['source'];ck(sha(opening)==r['sourceSHA']);a=np.load(opening);j=list(a['cells']).index(cell);x=np.load(f.with_suffix('.npz'))
 ck(all(np.isfinite(x[k]).all() for k in x.files));n=round(100/h);z=float(a['z'][j]);area=float(a['area'][j]);seeds=x['seeds'];end=x['pack'];ground=x['ground'];rel=x['release'];trace=x['trace'];ls=r['ledger'];ck(len(seeds)==2*n+1);ck(np.array_equal(seeds[:,0],np.arange(2*n+1)));ck(len(trace)==n);ck(trace[:,0]==np.arange(1,n+1)*h);ck(trace[:,1]>=1);ck(trace[:,1]<=r['maxPackets']);ck(r['maxPackets']<=2048);ck(seeds[:,1:]>0);ck(end[:,1:]>0);ck(ground[:,1:]>0);ck(rel[:,1]>0);ck((rel[:,2]>=0)&(rel[:,2]<=100));ck(r['Smax']<1);ck(r['forceResidual']<2e-13)
 # Array rows indexed by unique history IDs; one source per half-fall.
 books=[]
 for arr in (end,ground,rel):
  ck(arr[:,0]==arr[:,0].astype(int));ck(np.unique(arr[:,0]).size==len(arr));ck((arr[:,0]>=0)&(arr[:,0]<=2*n));p=np.zeros((len(seeds),2));p[arr[:,0].astype(int)]=arr[:,1:];books.append(p)
 F,G,R=books;ck(np.logical_or(F[:,1]==0,R[:,0]==0));near(seeds[:,2],F[:,1]+G[:,1]+R[:,0],3e-14,label='perSeedCount');lost=seeds[:,1]-F[:,0]-G[:,0];ck(lost>=-3e-14*seeds[:,1]);ck(np.logical_or(R[:,0]==0,F[:,0]==0));near(seeds[0,1:],np.array([a['I'][j,0],a['N'][j,0,2]]),0.);near(fs(seeds[1:,1]),ls['fall'],3e-14,label='fall');near(fs(seeds[1:,2]),ls['fallN'],3e-14,label='fall');near(fs(G[:,0]),ls['arrival'],3e-14,label='arrival');near(fs(G[:,1]),ls['settledN'],3e-14,label='arrival');near(fs(R[:,0]),r['releasedPerM2'],3e-14,label='release');near(fs(F[:,0]),x['I'][0,0],3e-14,label='end');near(fs(F[:,1]),x['N'][0,0,2],3e-14,label='end');near(fs(G[:,0])*area,r['arrivalKg'],3e-14,label='arrival');near(G[0,0]*area,ls['residentArrival']*area,3e-14);near(G[0,1],ls['residentSettledN'],3e-14)
 # Release event occurs after its own upper->lower introduction; the even
 # IDs enter in the second half-fall and can first phase next subcycle.
 for id,nr,t in rel:ck(t+1e-12>=math.floor(id/2)*h)
 if R[0,0]>0:near(R[0,1],r['residentRoot'],0.);near(R[0,0],r['residentReleasedPerM2'],0.)
 else:ck(r['residentRoot'] is None)
 ck(np.diff(trace[:,2:5],axis=0)>=0);near(trace[-1,2],ls['arrival'],0.);near(trace[-1,3],ls['settledN'],0.);near(trace[-1,4],r['releasedPerM2'],2e-14);near(trace[-1,5:7],x['I'][0],0.);near(trace[-1,7:9],x['N'][0,:,2],0.);near(fs(trace[:,-1]),ls['fallN'],3e-14)
 # Explicit stock closure independently from archived endpoints. Subulp
 # expansion remains separated in summations; tolerance is against stock,
 # not a reason to clip any particle or water transfer.
 Q0,C0,S0,N0,Ng0,V0,L0,I0,Sl0=(a[k][j] for k in ('q','C','s','N','Ng','V','vl','I','Sl'));Q,C,S,N,Ng,V,L,I,Sl=(x[k][0] for k in ('q','C','s','N','Ng','V','vl','I','Sl'));ck(C==C0);ck(N[:,1]==N0[:,1]);ck((I>0)==(N[:,2]>0));ck(np.all(N>=0));ck(np.all(V>=0));ck(np.all(L>=0));ck(S[0]>=0 and Sl>=0)
 lowerV=math.fsum((V[0],L[0],-V0[0],-L0[0]));near(lowerV,fs(lost)+ls['evap']-ls['deposit'],2e-12,scale=1e-3,label='lowerV');upperV=math.fsum((V[1],L[1],-V0[1],-L0[1]));near(upperV,I0[1]-I[1]-ls['fall'],2e-12,scale=1e-3,label='upperV');near(N0[1,2]-N[1,2],ls['fallN'],1e-11,scale=1.,label='upperCount');near(math.fsum((N[0,0],N[0,3],-N0[0,0],-N0[0,3])),r['releasedPerM2'],1e-11,scale=1.,label='eligibleCount');near(Ng-Ng0,r['settledN'],1e-11,scale=1.,label='groundCount')
 W0=math.fsum((*V0,*L0,*I0,S0[0],Sl0));W=math.fsum((*V,*L,*I,S[0],Sl));near(W0,W,2e-14,label='water');nt0=math.fsum((*N0.ravel(),Ng0));nt=math.fsum((*N.ravel(),Ng));near(nt0,nt,2e-14,label='count');near(math.fsum((S[0],Sl,-S0[0],-Sl0)),ls['arrival']+ls['deposit']-ls['evap'],3e-12,scale=1e-3,label='groundWater')
 # Energy with actual terrain elevation: q4 carries total enthalpy+KE;
 # altitude term uses fixed terrain and total atmospheric/ground mass.
 g=3.71;e0=math.fsum((*Q0[:,4],S0[1],S0[2],g*z*(fs(Q0[:,0])+S0[0])));e1=math.fsum((*Q[:,4],S[1],S[2],g*z*(fs(Q[:,0])+S[0])));near(e0,e1,3e-13,label='energy');near(Q[:,5],V.astype(np.longdouble)+L+I,2e-13,label='qView');near(Q[:,0],C.sum(axis=1).astype(np.longdouble)+V+L+I,2e-13,label='qView');ck(Q[:,7]==0)
 return dict(file=f.name,checks=count,sourceSHA=r['sourceSHA'],perSeedCountResidual=worst['perSeedCount'],endPackets=len(end),events=len(rel))
def main():
 out=[];before=0
 for f in sorted(P.glob('m*-c*-h*-*.json')):
  # only complete archives produced by final source with per-seed history.
  with np.load(f.with_suffix('.npz')) as x:
   if 'seeds' not in x.files:continue
  rr=check(f);rr['checks']-=before;before=count;out.append(rr)
 assert len(out)==22,('missing complete archives',len(out));result=dict(status='PASS',checks=count,files=out,worst=worst);(P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
if __name__=='__main__':main()
