"""Fresh independent actual radius lifetime quadrature, LSODA/RK45 root comparison and local shared-bank audit."""
import provider as V
import phase_event as E
from scipy.integrate import quad
import numpy as np,json,hashlib,math
P=V.P;D=V.D;K=V.K;m,z,*_=K.C.q101.inputs();f=np.load(D/'Q-180/hybrid-state-05.npz');q,I,N=[f[k]for k in ('q','I','N')];_,g=K.K138.geom(q,z,K.p);Pa=np.column_stack((g['Pb'],g['Pi']));out=[]
for c,l,k in ((256,1,4),(259,0,4),(319,1,1),(84,0,1),(240,1,1)):
 row=q[c,l];W=float(row[5]);d=float(row[0]-W);H=float(row[4]-.5*np.dot(row[1:4],row[1:4])/row[0]);old=float(I[c,l,k]);other=float(I[c,l].sum()-old);ne=float(N[c,l,k]);pp=float(Pa[c,l]);base=K.CO*ne*K.R0**3;r=(K.R0**3+old/(K.CO*ne))**(1/3)
 # Independent SI radius integration rather than solver's normalized log mass.
 def inv(rr):
  ice=K.CO*ne*(rr**3-K.R0**3);T=K.M.temp(H,d,W,other+ice);flux=K.M.flux(T,pp,d,W-other,ice,ne,K.R0,1.)
  assert flux<0.;return 3*K.CO*ne*rr*rr/(-flux)
 life,err=quad(inv,K.R0,r,epsabs=1e-10,epsrel=1e-10)
 dt=200.;ls=E.descending(old,other,ne,H,d,W,pp,dt,1.,2e-8,2e-11,'LSODA');rk=E.descending(old,other,ne,H,d,W,pp,dt,1.,2e-8,2e-11,'RK45')
 assert ls[0]==rk[0]==0 and ls[1]>=0 and rk[1]>=0 and abs(ls[1]-life)<1e-5 and abs(rk[1]-life)<1e-5,(c,l,k,life,ls,rk)
 result=dict(cell=c,layer=l,cohort=k,openingMantle=old,count=ne,radius=r,T=float(g['T'][c,l]),P=pp,lifetime=life,quadError=err,lsoda=ls[1],rk45=rk[1],lsodaError=abs(ls[1]-life),rk45Error=abs(rk[1]-life),oldBackwardEulerThreshold=old/abs(K.M.flux(K.M.temp(H,d,W,other),pp,d,W-other,0.,ne,K.R0,1.)))
 out.append(result);print(result,flush=True)
(P/'event-audit.json').write_text(json.dumps(dict(source=str(D/'Q-180/hybrid-state-05.npz'),cases=out,maxError=max(max(x['lsodaError'],x['rk45Error'])for x in out)),indent=2,allow_nan=False)+'\n')
