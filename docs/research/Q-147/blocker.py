"""Actual subsequent Q117 sensible endpoint failure: no repair applied."""
from pathlib import Path
import json,numpy as np
from scipy.optimize import brentq
import repair as y
P=Path(__file__).parent;q=y.q;q129=y.q129
def main():
 d=json.loads((P/'continue-index.json').read_text());last=d['chunks'][-1];assert d['status']=='fail closed';f=np.load(P/last['file']);origin=f['states'][-1].copy();t=d['elapsed'];out={'origin':origin};rows=[]
 original=q.sensible
 for i,r in enumerate([a for a in last['trialFailures']if a[0]==t]):
  trace=[]
  def wrap(A,U,M,C,dt,K=.1):
   trace.append(np.r_[A.ravel(),U,M,C,dt,K])
   return original(A,U,M,C,dt,K)
  q.sensible=wrap
  try:y.step(*q129.unpack(origin),r[2],q129.SOL[r[1]],strict=True);raise AssertionError('missing blocker')
  except ValueError as ex:assert str(ex)==r[3]
  finally:q.sensible=original
  v=trace[-1];A=v[:8].reshape(2,4);U,M,C,dt,K=v[8:];z=q.geom(A);T=z['t'][0];tg=q.soil(U,M,C);gas=A[0,:2].sum();f=A[0,2];loG=85 if M>0 else 80;hiG=200 if M>0 else 400;loA=85 if f>0 else 80;hiA=200 if f>0 else 400;low=max(q.Ug(loG,M,C)-U,A[0,3]-q.H(hiA,gas,f));high=min(q.Ug(hiG,M,C)-U,A[0,3]-q.H(loA,gas,f));a,b=(0.,min(high,K*dt*(T-tg)))if T>tg else(max(low,K*dt*(T-tg)),0.)
  def fun(v):return v-K*dt*(q.decode(A[0,3]-v,gas,f)-q.soil(U+v,M,C))
  endpoint=a if fun(a)>0 else b;B=A.copy();B[0,3]-=endpoint;book,ds=q.check(B,U+endpoint,M,A,U,M,C)
  # Diagnostic finite supported phase transition at boundary: isothermal/post-H
  # all-gas limit, no ignored tiny mass. May be viable next research but no
  # coupled finite rate constructed or accepted here.
  c=A.copy();c[0,0]+=c[0,2];c[0,2]=0.;zz=q.geom(c);bk,s=q.check(c,U,M,A,U,M,C)
  phase=dict(convertedKg=float(f),sameH=True,allGasT=float(zz['t'][0]),partialPa=float(zz['pc'][0]),sat200=float(np.exp(q.log_sat(200))),dS=float(s),ledger=bk.tolist())
  # Evaluate inherited sensible from all-gas diagnostic only; not continuation.
  try:bb,uu,ss=original(c,U,M,C,dt,K);phase.update(hypotheticalHeat=ss['heat'],hypotheticalT=q.geom(bb)['t'].tolist(),hypotheticalS=ss['S'])
  except ValueError as ex:phase['hypotheticalFail']=str(ex)
  out['traces'+str(i)]=np.array(trace);out['supported'+str(i)]=np.r_[B.ravel(),U+endpoint,M,C]
  rows.append(dict(h=r[2],elapsed=t,forcingIndex=r[1],Ls=float(q129.END[r[1]]),stage='P'+str((len(trace)-1)//q129.N+1),band=(len(trace)-1)%q129.N,A=A.tolist(),T=z['t'].tolist(),Tg=tg,P=z['p'].tolist(),groundFrost=float(M),dt=float(dt),K=float(K),bounds=[float(low),float(high)],bracket=[float(a),float(b)],residual=[float(fun(a)),float(fun(b))],unconstrainedExplicitQ=float(K*dt*(T-tg)),supportedBoundaryHeat=float(endpoint),supportedBoundaryT=q.geom(B)['t'].tolist(),supportedBoundaryEntropy=float(ds),supportedBoundaryLedger=book.tolist(),diagnosticCompleteSublimation=phase,reason=r[3]));print(rows[-1],flush=True)
 np.savez_compressed(P/'blocker.npz',**out);(P/'blocker.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':main()
