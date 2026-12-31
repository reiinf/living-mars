"""Actual tailclear opening stage frozen mix/fall, then direct Q167 broadband diagnostic of same-state cell."""
import cohorts as K
import numpy as np,math,json,hashlib
P=K.P;f=np.load(P/'tailclear-first.npz');I=f['I0'];N=f['N0'];q=f['q0'];s=f['s0'];m,z,*_=K.C.q101.inputs();r0=K.radius(I,N)
with K.X.K.K.scoped():
 q,mix,ff=K.C.vertical_mix(q,z,m,f['record'][0],1000.,K.C.OMEGA,K.p)
 I,_=K.transport_mix(I,ff['mixMass'],f['q0'][:,:,0]);N,_=K.transport_mix(N,ff['mixMass'],f['q0'][:,:,0]);q,_=K.sync(q,I);g=K.validate(q,I,N,z,True)
 frac=-np.expm1(-g['rate'][:,1]*f['record'][0]);F=I[:,1]*frac;Fn=N[:,1]*frac;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;r=K.radius(I,N);c,l,k=np.argwhere((I>0)&(r>100e-6))[0]
 q,_=K.sync(f['q0']+f['mix_dq']+f['fall_dq'],I);_,g=K.K138.geom(q,z,K.p);T=g['T'][c];Pbase=np.r_[g['Pb'][c],g['Pi'][c]];Ts,_,_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);S=K.C.q101.q83.sun(m,f['record'])[c];la=np.degrees(np.arcsin(m.xyz[c,2]));alb=.2 if la>=50 else .3 if la<=-50 else .23;flux,meta=K.optical_column(float(Ts[c]),T,q[c],I[c],N[c],float(S),float(S/f['record'][3]),alb)
 moments=np.zeros((2,37,3));large=np.zeros_like(moments);rr=r[c]*1e6
 for j,jj in np.argwhere(I[c]>0):
  props=K.O.properties(float(T[j]),float(rr[j,jj])) if rr[j,jj]<=100 else K.L.properties(float(T[j]),float(rr[j,jj]));a=N[c,j,jj]*math.pi*(rr[j,jj]*1e-6)**2;mm=np.vstack(props)*a;moments[j]+=mm
  if rr[j,jj]>100:large[j]+=mm
 calc=K.L.flux_moments(float(Ts[c]),T,q[c],moments,float(S),float(S/f['record'][3]),alb);assert np.max(abs(calc-flux))<1e-9;om=K.L.flux_moments(float(Ts[c]),T,q[c],moments-large,float(S),float(S/f['record'][3]),alb)
 result=dict(cell=int(c),layer=int(l),cohort=int(k),rUm=float(rr[l,k]),T=float(T[l]),P=float(Pbase[l]),mantle=float(I[c,l,k]),count=float(N[c,l,k]),representedCount=float(m.area[c]*N[c,l,k]),swTauLarge=float(large[l,0,0]),maxTauLarge=float(large[l,:,0].max()),swTauLayer=float(moments[l,0,0]),flux=flux.tolist(),counterfactualOmitLargeOpticalOnly=(flux-om).tolist(),independentFluxError=float(np.max(abs(calc-flux))),incident=float(S),totalPositiveCohorts=int(np.count_nonzero(I>0)),oldOpeningMaxR=float(r0.max()),sourceSHA=hashlib.sha256((K.P/'tailclear-first.npz').read_bytes()).hexdigest())
(K.P/'tail-row.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
