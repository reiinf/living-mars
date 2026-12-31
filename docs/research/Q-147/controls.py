"""Actual Q141 rejected trials and Q123 prior successful/heldout guard controls."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve()
import repair as y
x=y.x;q=y.q129
def main():
 b=json.loads((P.parent/'Q-141/blocker.json').read_text());archive=np.load(P.parent/'Q-141/blocker.npz',allow_pickle=False);origin=archive['origin'];out={};rows=[]
 for i,r in enumerate(b):
  A=archive['contact'+str(i)];U,M,C=archive['ground'+str(i)];old,s=y.OLD(A,U,M,C);assert np.array_equal(old,A)and s['status']=='fail closed';B,t=y.adjust(A,U,M,C);assert t['status']=='pass' and 'thermalBound'in t
  # Exact legacy trial rejected at C2 then actual corrected full step from
  # identical source. Subsequent guard may fail, explicitly retain reason.
  try:x.step(*q.unpack(origin),r['step'],q.SOL[r['forcingIndex']],strict=True);raise AssertionError('missing Q141 failure')
  except ValueError as ex:assert str(ex)==r['reason']
  status='pass';reason=None
  try:AA,UU,MM,st,stage,events,calls,fixes=y.step(*q.unpack(origin),r['step'],q.SOL[r['forcingIndex']],strict=True);assert len(fixes)>0;out['full'+str(i)]=q.pack(AA,UU,MM);out['stage'+str(i)]=stage
  except ValueError as ex:status='fail closed';reason=str(ex)
  rows.append(dict(id=i,h=r['step'],legacyReason=r['reason'],fullStatus=status,fullReason=reason,**t));out['contact'+str(i)]=np.stack((np.r_[A.ravel(),U,M,C],np.r_[B.ravel(),U,M,C]));print('blocked trial',r['step'],t['heatJm2'],t['dS'],status,reason,flush=True)
 a=np.load(P.parent/'Q-123/endpoints.npz');prior=json.loads((P.parent/'Q-123/endpoints.json').read_text());parity={}
 for r in prior:
  v=a[str(r['id'])];A=v[0,:8].reshape(2,4);U,M=v[0,8:];B,t=y.adjust(A,U,M,r['C']);assert np.array_equal(B,v[1,:8].reshape(2,4)) and t=={k:r[k]for k in t};parity[t['mode']]=parity.get(t['mode'],0)+1
 held=json.loads((P.parent/'Q-123/feedback.json').read_text())['rows'];n=0;count=0
 with np.load(P.parent/'Q-123/feedback-new.npz')as f:
  for r in held:
   if not r['key'].startswith('new'):continue
   n+=1;key=r['key']+'_adj_';C=r['C'];pairs=[(f[key+'input'],f[key+'state'][0]),*zip(f[key+'pre'],f[key+'post'])]
   for a,b0 in pairs:
    B,t=y.adjust(a[:8].reshape(2,4),a[8],a[9],C);assert np.array_equal(B,b0[:8].reshape(2,4));count+=1
 # same deliberately unsupported historical hot solid transfer; no invented cooling.
 a=np.array([[80.,1.,0.,81*y.q.hg(300.)],[40.,1.,5.,y.q.H(150.,41.,5.)]]);B,t=y.adjust(a,0.,0.,1e5);assert t['status']=='fail closed'and np.array_equal(a,B)
 # independent synthetic bound: upper starts at 200 K, no admissible heat,
 # same trace ice as Q141; old/repair may not discard it.
 a=archive['contact0'].copy();a[1,3]=y.q.H(200.,a[1,:2].sum(),a[1,2]);a[0,3]=y.q.H(201.,a[0,:2].sum(),a[0,2]);U,M,C=archive['ground0'];B,t0=y.adjust(a,U,M,C);assert t0['status']=='fail closed' and np.array_equal(B,a)
 out['noheat']=np.r_[a.ravel(),U,M,C];np.savez_compressed(P/'controls.npz',**out)
 result=dict(trials=rows,priorEndpointModes=parity,heldoutCases=n,heldoutParity=count,hotSolidFail=t,noThermalSupportFail=t0)
 (P/'controls.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(parity,n,count,'negative controls pass',flush=True)
if __name__=='__main__':main()
