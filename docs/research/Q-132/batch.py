"""Retarget Q126 actual cloud heat to verified Q130 batched optical rows only."""
from pathlib import Path
import sys,importlib.util,inspect,contextlib,numpy as np
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q126=load('q132_q126opt',D/'Q-126/optics.py');q130=load('q132_q130',D/'Q-130/model.py');coupled=q126.coupled;prior=q126.prior;ORIG=q126.cloud_heat
source=inspect.getsource(ORIG)
old=""" for i in np.flatnonzero(cloud):
  # Inherited finite Q89/Q119 gas and Q125 two-stream/slant guards execute per cell.
  gl,al,orr,LW=q125.lw(float(Ts[i]),a['T'][i],q[i],True,True)
  mu=float(S[i]/record[3]);eff,cloudSW,ref,SW=q125.sw(float(S[i]),mu,float(alb[i]),tau[i],True)
"""
new=""" ids=np.flatnonzero(cloud)
 gBatch,aBatch,oBatch,dBatch=q130.lw(Ts[ids],a['T'][ids],q[ids],True,True)
 eBatch,cBatch,rBatch,_=q130.sw(S[ids],S[ids]/record[3],alb[ids],tau[ids],True)
 for j,i in enumerate(ids):
  gl,al,orr,LW=gBatch[j],aBatch[j],oBatch[j],{'pr':dBatch['pr'][j]}
  eff,cloudSW,ref=eBatch[j],cBatch[j],rBatch[j]
"""
assert source.count(old)==1
ns=dict(ORIG.__globals__,q130=q130);exec(compile(source.replace(old,new),'<Q132 Q126 exact batch optics>','exec'),ns);BATCH=ns['cloud_heat']
@contextlib.contextmanager
def scoped(p0,*,clouds=True,fast=True,batched=True):
 if q126.cloud_heat is not ORIG:raise RuntimeError('nested Q132 scope')
 if batched:q126.cloud_heat=BATCH
 try:
  with q126.scoped(p0,clouds=clouds,fast=fast):yield
 finally:q126.cloud_heat=ORIG
