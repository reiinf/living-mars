"""Independent Q55 archived budgets and small heldouts (not production)."""
import json,math,hashlib
import numpy as np
from pathlib import Path
import column as c
p=c.P;N=0;worst={}
def check(a,k):
 global N
 N+=1
 if not a:raise AssertionError(k)
def eq(a,b,t,k):
 worst[k]=max(abs(a-b),worst.get(k,0.));check(abs(a-b)<=t,(k,a,b,t))
def H(T,d,V,I,L):
 return p.cp*d*T+sum(m*float(c.th.phase_enthalpy(T,k,p)) for m,k in [(V,'vapour'),(I,'ice'),(L,'liquid')] if m>0)
def budget(r):
 d=np.array(r['dry']);w=np.array(r['W']);V=np.array(r['V']);I=np.array(r['I']);L=np.array(r['L']);T=np.array(r['T']);z=np.array(r['z'])
 F=r['surfaceW'];Ls=r['surfaceL'];Ts=r['surfaceT'];Td=r['deepT'];P=np.array(r['Pbase'])
 check(min(*d,*V,*I,*L,F,Ls)>=-1e-12,'finite stocks')
 for j in range(len(d)):
  eq(w[j],V[j]+I[j]+L[j],1e-12,'phase mass')
  eq(P[j],p.g*sum(d[j:]+w[j:]),1e-10,'base weight')
  pv=P[j]*(p.Rv*V[j])/(p.R*d[j]+p.Rv*V[j])
  ps=float(c.th.psat(T[j],'ice' if T[j]<=c.th.TM else 'liquid'))
  check(pv<=ps+1e-8,'saturation ceiling')
  if I[j]+L[j]>1e-10:eq(pv,ps,1e-8,'saturated phase')
 E=math.fsum(H(t,di,va,ic,li)+(di+wi)*p.g*zi for t,di,va,ic,li,wi,zi in zip(T,d,V,I,L,w,z))
 E+=c.CS*Ts+H(Ts,0.,0.,F-Ls,Ls)+c.CD*Td
 return np.array([sum(d),sum(w)+F,E])
r=json.loads(Path('results.json').read_text())
for rel,h in r['source_sha'].items():check(hashlib.sha256((c.ROOT/rel).read_bytes()).hexdigest()==h,'source hash')
for name,o in r['cases'].items():
 i=budget(o['initial']);cool=o['controls']['cooling']
 for j,tol,k in [(0,1e-8,'dry'),(1,1e-10,'water'),(2,1e-4,'energy')]:eq(i[j],o['initial_budget'][j],tol,k)
 for q in o['history']+[dict(t=o['seconds'],**o['final'])]:
  b=budget(q);b[2]+=cool*q['t']
  for j,tol,k in [(0,1e-8,'dry'),(1,1e-10,'water'),(2,1e-4,'energy')]:eq(b[j],i[j],tol,k)
# Independent height reference formula and matched centroid.
q,s,z=c.init();Plo=p.g*sum(q[:,0]);Pup=p.g*q[1,0];H0=p.R*285/p.g
eq(z[1],H0*math.log(Plo/Pup),1e-8,'hypsometric')
# Different arbitrary stable finite parcels, no ground or external forcing: analytical equal mass mix.
d=np.array([2100.,1300.]);w=np.array([12.,1.5]);T=np.array([290.,260.]);q=np.column_stack([d+w,np.zeros((2,3)),p.cp*d*T+w*c.th.phase_enthalpy(T,'vapour',p),w,w,np.zeros(2)])
q,T=c.project(q,p);z=np.array([500.,8000.]);f=min(q[:,0])*(1-math.exp(-.002*30.));transfer=f*(q[0]/q[0,0]-q[1]/q[1,0]);transfer[0]=0
y,rec=c.vertical(q,z,p,30.,.002,0.)
for k in (0,4,5):eq(y[0,k],q[0,k]-transfer[k],1e-7,'counter parcel');eq(y[1,k],q[1,k]+transfer[k],1e-7,'counter parcel')
# Finite upper liquid donor heldout at warm saturation, downward enthalpy+GPE (not ice-only original).
d=np.array([4000.,3500.]);w=np.array([30.,400.]);S=d+w;V=np.array([min(w[j],p.R/p.Rv*d[j]*float(c.th.psat(278,'liquid'))/(p.g*sum(S[j:])-float(c.th.psat(278,'liquid')))) for j in (0,1)])
L=w-V;T=np.array([278.,278.]);q=np.column_stack([S,np.zeros((2,3)),[H(t,di,vi,0,li) for t,di,vi,li in zip(T,d,V,L)],w,V,L]);q,T=c.project(q,p)
check(q[1,7]>0,'upper liquid donor')
fl=q[1,7]*(1-math.exp(-.0002*180.));hh=fl*float(c.th.phase_enthalpy(T[1],'liquid',p))
y,rec=c.vertical(q,z,p,180.,0.,.0002);heldout_liquid_fall=float(rec['liquid_fall'])
eq(rec['liquid_fall'],fl,1e-12,'liquid fall');eq(y[0,4],q[0,4]+hh+fl*p.g*(z[1]-z[0]),1e-6,'liquid enthalpy/GPE');eq(y[1,4],q[1,4]-hh,1e-6,'liquid donor E')
# Centroid surface operation has net ground GPE paid from ground, check alternate z.
q,s,z=c.init();a,b=c.collapse(q,z,p);zalt=np.array([1700.]);i=c.inventory(a,s,zalt,p);a2,s2,fl,res=c.step(a,s,zalt,p,120.,mix=0.,fall=0.,k=2e-7,settle=0.,cooling=10.,sensible=.1,conductance=.3)
eq(c.inventory(a2,s2,zalt,p)[2]-i[2],-1200.,1e-5,'centroid energy')
eq(fl['ground_gpe'],(a2[0,0]-a[0,0])*p.g*zalt[0],1e-9,'centroid mass GPE')
out=dict(checks=N,worst=worst,heldout_liquid_fall_kg=heldout_liquid_fall)
Path('peer-review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
