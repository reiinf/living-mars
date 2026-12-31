"""Exact subsequent Q153 blocker, capture actual contact/raw caloric state.
No new physics accepted, diagnostic conditional gas endpoint only."""
from pathlib import Path
import json,numpy as np,math
from scipy.optimize import brentq
import bridge as y
P=Path(__file__).parent;q=y.q;q129=y.q129;r=y.r
def main():
 d=json.loads((P/'continue-index.json').read_text());last=d['chunks'][-1];assert d['status']=='fail closed';origin=np.load(P/last['file'])['states'][-1].copy();t=d['elapsed'];out={'origin':origin};rows=[]
 original=r.contact;geo=q.geom
 for i,a in enumerate([a for a in last['trialFailures']if a[0]==t]):
  trace=[];invalid=[];calls=[]
  def cap(A,U,M,enabled=True):
   trace.append(q129.pack(A,U,M));return original(A,U,M,enabled)
  def gcap(A):
   try:return geo(A)
   except ValueError as ex:invalid.append((A.copy(),str(ex)));raise
  r.contact=cap;q.geom=gcap
  try:y.step(*q129.unpack(origin),a[2],q129.SOL[a[1]],strict=True,conditional=True);raise AssertionError('missing blocker')
  except ValueError as ex:assert str(ex)==a[3]
  finally:r.contact=original;q.geom=geo
  out['traces'+str(i)]=np.array(trace);out['invalid'+str(i)]=np.array([a for a,b in invalid]).reshape(-1,2,4)
  row=dict(h=a[2],elapsed=t,forcingIndex=a[1],Ls=float(q129.END[a[1]]),reason=a[3],contactTraceCount=len(trace),invalidCount=len(invalid))
  if 'band12 contact' in a[3]:
   v=trace[-1][12];A=v[:8].reshape(2,4);U,M=v[8:];C=q129.C[12];z=q.geom(A);T=z['t'];rho=q.R*z['n']/z['mass'];Tl,Tu=T;loT=85 if A[0,2]>0 else 80;hiT=200 if A[1,2]>0 else 400;capQ=min(A[0,3]-q.H(max(Tu,loT),z['gas'][0],A[0,2]),q.H(min(Tl,hiT),z['gas'][1],A[1,2])-A[1,3]);B=A.copy();B[:,3]+=np.array([-capQ,capQ]);bb=q.geom(B);book,S=q.check(B,U,M,A,U,M,C);out['contact'+str(i)]=v;out['boundary'+str(i)]=np.r_[B.ravel(),U,M]
   # Conditional fixed-H ice conversion diagnostic; entire path must
   # stay within measured T and undersaturation; then actual legacy contact.
   E=A.copy();phase=[]
   for j in range(2):
    if A[j,2]<=0:continue
    f=A[j,2];E[j,0]+=f;E[j,2]=0.;zz=q.geom(E);aff0=float(np.log(z['x'][j])+z['meanLog'][j]-q.log_sat(T[j]));aff1=float(np.log(zz['x'][j])+zz['meanLog'][j]-q.log_sat(zz['t'][j]));phase.append(dict(layer=j,donor=float(f),Tbefore=T[j],Tafter=zz['t'][j],affinityBefore=aff0,affinityAfter=aff1))
   zz=q.geom(E);b,Sph=q.check(E,U,M,A,U,M,C);RR,info=r.adjust(E,U,M,C)
   row.update(stage='C'+str(len(trace)),band=12,lat=35,A=A.tolist(),T=T.tolist(),groundT=float(q.soil(U,M,C)),P=z['p'].tolist(),D=float(r.old.contrast(A)),rhoR=rho.tolist(),thermalBound=float(capQ),boundaryT=bb['t'].tolist(),boundaryD=float(r.old.contrast(B)),boundaryS=float(S),boundaryLedger=book.tolist(),diagnosticPhase=phase,diagnosticPhaseS=float(Sph),diagnosticPhaseLedger=b.tolist(),diagnosticContact=info)
   out['diagnostic'+str(i)]=np.stack((np.r_[E.ravel(),U,M],np.r_[RR.ravel(),U,M]))
  elif invalid:
   A,reason=invalid[-1];row.update(stage='after_C'+str(len(trace)),invalidState=A.tolist(),invalidReason=reason,hotSolid=[dict(layer=j,ice=float(A[j,2]),excessH=float(A[j,3]-q.H(200.,A[j,:2].sum(),A[j,2])),allgasT=float(q.TR+A[j,3]/(q.CP*A[j,:3].sum())))for j in range(2)if A[j,2]>0 and A[j,3]>q.H(200,A[j,:2].sum(),A[j,2])+1e-6])
  rows.append(row);print(row,flush=True)
 np.savez_compressed(P/'blocker.npz',**out);(P/'blocker.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':main()
