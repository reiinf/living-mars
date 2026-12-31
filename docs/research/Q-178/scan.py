from pathlib import Path
import sys,json,numpy as np,math
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-168'));import cohorts as K
def preheat(name):
 A=dict(np.load(D/'Q-168'/(name+'-first.npz')));m,z,*_=K.C.q101.inputs()
 class Done(Exception):pass
 old=K.heat;out={}
 def capture(q,s,I,N,z,m,rec,omega,broad):
  _,g=K.K138.geom(q,z,K.p);out.update(q=q,s=s,I=I,N=N,T=g['T']);raise Done
 K.heat=capture
 try:K.run_step(*(A[k+'0']for k in ('q','s','I','N','U','Ng')),z,m,A['record'],K.C.OMEGA,var=.1,bins=3,alpha=1,broad=True,reverse=False)
 except Done:pass
 finally:K.heat=old
 return out
if __name__=='__main__':
 for name in ('tailbroad','broad'):
  a=preheat(name);I=a['I'];N=a['N'];r=K.radius(I,N)*1e6;T=np.broadcast_to(a['T'][:,:,None],r.shape);area=N*np.pi*(r*1e-6)**2;mask=I>0
  print(name,len(r[mask]),'T',np.quantile(T[mask],[0,.1,.5,.9,1]),'r',np.quantile(r[mask],[0,.1,.5,.9,1]),'area',np.quantile(area[mask],[0,.1,.5,.9,1]),'W',K.O.W[[0,-1]])
  for tlo,thi in zip(range(180,240,10),range(190,250,10)):
   print(tlo,[(str((lo,hi)),int(np.sum(mask&(T>=tlo)&(T<thi)&(r>=lo)&(r<hi))),int(np.sum(mask&(T>=tlo)&(T<thi)&(r>=lo)&(r<hi)&(area>1e-5)))) for lo,hi in zip([.79,2,6,16,36,60,82,100,110],[2,6,16,36,60,82,100,110,150])])
