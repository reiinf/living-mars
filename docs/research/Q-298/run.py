"""Finite dry coupon, contiguous same MMS packing at fixed CO2 pressure.
Insulated external faces; no source energy after initial state."""
import argparse,json,math,numpy as np
import model as x
from codec import encode_temperature,decode_temperature
P=x.P
TIMES=np.array([300.,600.,1200.,3600.,7200.,21600.,43200.,88775.])

def run(name,rho,pressure,refine,dt,constant=False):
 mat=x.Material(rho,pressure,constant);dz,nc,geo=x.geometry(refine);T0=np.r_[np.full(nc,245.),np.full(len(dz)-nc,292.)];T=T0.copy();E0=dz*mat.H(T0);total0=sum(E0);t=0.;rows=[];flowcum=0.;maxres=0.;maxcum=0.;maxfluxres=0.
 for target in TIMES:
  while t<target:
   h=min(dt,target-t);old=T.copy();T,flux,de,err,total,it=x.step(mat,T,dz,h);flowcum-=float(h*flux[nc-1]);t+=h;Et=dz*mat.H(T);cum=float(np.sum(Et,dtype=np.longdouble)-np.longdouble(total0));delivered=float(sum(E0[nc:]-Et[nc:]));maxres=max(maxres,err);maxcum=max(maxcum,abs(cum));maxfluxres=max(maxfluxres,abs(delivered-flowcum))
   assert abs(cum)<4e-6 and abs(delivered-flowcum)<4e-6
   rows.append(dict(t=t,dt=h,T=T.copy(),flux=flux,net=de,nodeResidual=err,stepResidual=total,cumResidual=cum,sourceOut=delivered,cumFlux=flowcum,iterations=it,contactT=x.face(mat,T,dz,nc)))
 arr={k:np.array([r[k]for r in rows])for k in rows[0]};file=P/(name+'.npz')
 # Full exact temperature trajectory and per-step ledger retained. Face/net
 # vectors are deterministic from adjacent rows and material law; retain
 # exact original vectors at marked times to test that reconstruction,
 # avoiding a redundant ~3x archive.
 markIndex=np.array([np.where(arr['t']==t0)[0][0]for t0 in TIMES]);packed={k:v for k,v in arr.items()if k not in ('flux','net','T')};packed.update(markIndex=markIndex,fluxMarks=arr['flux'][markIndex],netMarks=arr['net'][markIndex],**encode_temperature(arr['T']));assert np.array_equal(decode_temperature(packed),arr['T']);np.savez_compressed(file,**packed,initialT=T0,dz=dz,receiverCells=nc,requested=TIMES)
 eq=float(mat.invH(total0/sum(dz)));key=[]
 for sec in TIMES:
  i=np.where(arr['t']==sec)[0][0];key.append(dict(t=float(sec),sourceOutJm2=float(arr['sourceOut'][i]),contactT=float(arr['contactT'][i]),minT=float(arr['T'][i].min()),maxT=float(arr['T'][i].max())))
 out=dict(name=name,rho=rho,P_Pa=pressure,refine=refine,nominalDt=dt,constant=constant,material=mat.metadata(),geometry=geo,source='initial same MMS warm region, contiguous, not Q290 source',T_cold=245.,T_hot=292.,receiverCells=nc,sourceCells=len(dz)-nc,initialExcessJm2=total0,equilibriumK=eq,steps=len(rows),maxNodeResidual=maxres,maxCumulativeResidual=maxcum,maxSourceFluxResidual=maxfluxres,marks=key,file=file.name,sha=x.sha(file))
 (P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(name,len(rows),'last delivered',key[-1]['sourceOutJm2'],'face',key[-1]['contactT'],'res',maxcum,maxfluxres,flush=True)
CASES=[(f'mms-{rho}-{p}-r4',rho,p,4,300.,False)for rho in (1540,1660)for p in (400,600,800,1000)]+[('mms-1540-600-r2',1540,600,2,300.,False),('mms-1540-600-r8',1540,600,8,150.,False),('mms-1540-600-r8-dt75',1540,600,8,75.,False),('mms-1660-400-r2',1660,400,2,300.,False),('mms-1660-400-r8',1660,400,8,150.,False),('mms-1660-400-r8-dt75',1660,400,8,75.,False),('constant-1540-600-r8',1540,600,8,75.,True),('constant-1660-400-r8',1660,400,8,75.,True)]
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('case',choices=[c[0]for c in CASES]+['all']);a=ap.parse_args()
 for c in CASES:
  if a.case in ('all',c[0]):run(*c)
