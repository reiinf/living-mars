"""Independent geometry, volume/energy and operator-equivalence QA."""
import json,math,random,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from model import *
HERE=Path(__file__).parent
checks=0;worst={'curve_volume_m3':0.,'curve_energy_m4':0.,'curve_inverse_m3':0.,'hybrid_pair_m3':0.,'hybrid_pair_energy_m4':0.};rng=np.random.default_rng(5201)
def check(b):
 global checks
 checks+=1
 if not b:raise AssertionError(checks)
# Direct sums independent of prefix formula, repeated elevations, varying area.
for _ in range(120):
 n=int(rng.integers(1,35));z=rng.integers(-20,25,n).astype(float);A=np.exp(rng.uniform(-2,5,n));c=Curve(z,A)
 for H in list(rng.uniform(-25,40,5))+[float(z.min()),float(z.max())]:
    V=float(np.sum(A*np.maximum(0,H-z)));v=c.volume(H);err=abs(V-v);worst['curve_volume_m3']=max(worst['curve_volume_m3'],err);check(err<1e-11*max(1,V))
    if V>0:
      h=c.level(V);check(abs(h-H)<1e-10)
    x=A*np.maximum(0,H-z);E=float(np.sum(z*x+.5*x*x/A));err=abs(c.energy(V)-E);worst['curve_energy_m4']=max(worst['curve_energy_m4'],err);check(err<1e-10*max(1,abs(E)))
 for v in (1e-7,1.,100.,1e5):
    err=abs(c.volume(c.level(v))-v);worst['curve_inverse_m3']=max(worst['curve_inverse_m3'],err);check(err<1e-9*max(1,v))
# Random grids; full versus pruned SAME floating states, and no new wet head maximum.
for j in range(25):
 z=rng.uniform(-2,2,(7,8));valid=rng.random(z.shape)>.08;valid[2,3]=True
 g=q48.Grid.rectangular(z,10.,11.,valid);v=np.zeros(z.shape)
 ids=np.flatnonzero(valid.ravel())
 if j%5:v.ravel()[rng.choice(ids,3,replace=False)]=rng.uniform(.1,50,3)
 g2,info=prune(g,v)
 p=q48.Friction();full=q48.evolve(g,v,p,40.,5.,record=2);reduced=q48.evolve(g2,v,p,40.,5.,record=2)
 check(np.array_equal(full['final'],reduced['final']))
 check(full['rows'][-1]['gross_transport_m3']==reduced['rows'][-1]['gross_transport_m3'])
 check(maxwet(g,full['final'])<=maxwet(g,v)+1e-8)
# Independent direct scalar pair: two pools with arbitrary different beds and area.
# Same force equation but volume inversion by Brent on direct cell sum, no Curve.
def direct_v(z,A,H):return float(np.sum(A*np.maximum(0.,H-z)))
def direct_h(z,A,V):
 if V==0:return float(z.min())
 return brentq(lambda H:direct_v(z,A,H)-V,float(z.min()),float(z.max()+V/A.min()+1),xtol=1e-14)
def direct_E(z,A,V):
 H=direct_h(z,A,V);v=A*np.maximum(0.,H-z);return float(np.sum(z*v+.5*v*v/A))
p=q48.Friction()
for j in range(120):
 z=rng.uniform(0,2,4);A=np.exp(rng.uniform(0,4,4));H1=float(z[:2].min()+rng.uniform(0,2));H2=float(z[2:].min()+rng.uniform(0,2))
 v=np.r_[A[:2]*np.maximum(0,H1-z[:2]),A[2:]*np.maximum(0,H2-z[2:])][None,:]
 g=q48.Grid(z[None,:],A[None,:],10.,9.);z=g.z.copy()
 m=np.array([[True,True,False,False]]);n=~m;h=Hybrid(g,[m,n],v)
 # pool 0 cell1 faces pool1 cell2; independent two-way host after transfer.
 S0,S1=map(float,h.pool);a,b=1,2;dt=float(rng.uniform(.1,100))
 za,zb=z[a],z[b];H0=max(za,direct_h(z[:2],A[:2],S0));H1=max(zb,direct_h(z[2:],A[2:],S1));fwd=H0>=H1
 Zs,As,Zd,Ad,s,d,za,zb=(z[:2],A[:2],z[2:],A[2:],S0,S1,za,zb) if fwd else (z[2:],A[2:],z[:2],A[:2],S1,S0,zb,za)
 sill=max(za,zb);hs=max(za,direct_h(Zs,As,s));hd=max(zb,direct_h(Zd,Ad,d));up=max(0.,s-direct_v(Zs,As,sill))
 if hs<=max(hd,sill) or up<=0:x=0.
 else:
    def flux(x):
       Hs=max(za,direct_h(Zs,As,max(0,s-x)));Ht=max(zb,direct_h(Zd,Ad,d+x));over=max(0,Hs-sill);S=max(0,(Hs-Ht)/10.)
       if over<=0 or S<=0:return 0.
       alpha=3*p.nu/over;beta=p.g*over*S;gamma=p.g*p.n*p.n/over**(1/3)
       u=2*beta/(alpha+math.sqrt(alpha*alpha+4*gamma*beta))
       return 9*over*u
    x=brentq(lambda x:x-dt*flux(x),0,up,xtol=1e-12)
 try:q,D,fr,re=h.pair(a,b,10.,9.,dt,p)
 except ValueError as ex:
    check('receiving contact' in str(ex) and x>0 and direct_h(Zd,Ad,d+x)<=zb+1e-8);continue
 err=abs(q-x);worst['hybrid_pair_m3']=max(worst['hybrid_pair_m3'],err);check(err<1e-8*max(1,x))
 check(abs(h.stock()-S0-S1)<1e-11*max(1,S0+S1));check(np.all(h.pool>=0))
 pe=direct_E(z[:2],A[:2],S0)+direct_E(z[2:],A[2:],S1)-direct_E(z[:2],A[:2],h.pool[0])-direct_E(z[2:],A[2:],h.pool[1])
 err=abs(pe-D);worst['hybrid_pair_energy_m4']=max(worst['hybrid_pair_energy_m4'],err);check(err<1e-9*max(1,abs(pe),S0+S1))
# Guard against inventing instantaneous redistribution for a non-level initial pool.
g=q48.Grid.rectangular(np.array([[0.,0.]]),10.,10.)
try:Hybrid(g,[np.ones(g.shape,bool)],np.array([[2.,0.]]))
except ValueError:check(True)
else:check(False)
# Geometry-specific counterexamples: no connected interior and perched receiving face.
g=q48.Grid.rectangular(np.array([[0.,10.,0.]]),10.,10.)
try:Hybrid(g,[np.ones(g.shape,bool)],np.zeros(g.shape))
except ValueError as ex:check('disconnected' in str(ex))
else:check(False)
g=q48.Grid.rectangular(np.array([[0.,10.,5.,4.]]),10.,10.);m=np.array([[True,True,True,False]]);v=np.array([[100.,0.,0.,200.]])
h=Hybrid(g,[m],v)
try:h.pair(2,3,10.,10.,10.,q48.Friction())
except ValueError as ex:check('receiving contact' in str(ex));check(h.stock()==300.)
else:check(False)
r=json.loads((HERE/'results.json').read_text());q=r['cases']
for k,a in q.items():
 if 'rejected' in a:check('pool' in a['rejected']);continue
 if 'hybrid' in k or k.startswith('synthetic'):
    for row in a['rows']:
      check(abs(row['volume_residual_m3'])<1e-9*max(1,a.get('initial_stock_m3',a['rows'][0]['volume_m3'])))
      check(abs(row['field_vs_book_m3'])<1e-9*max(1,a['rows'][0]['volume_m3']))
      check(abs(row['PE_residual_J'])<1e-5*max(1,a['rows'][0]['volume_m3']))
      check(row['surface_liquid_m3']>=0 and row['immobile_m3']>=0 and row['sink_m3']>=0)
 for k2 in ('dry','subthreshold'):
    if k.startswith('synthetic-'+k2+'-'):check(a['rows'][-1]['gross_transport_m3']==0)
 if k.startswith('synthetic-first-'):check(abs(a['final_values_m3'][0][1]-100*(.55+.25)/3)<1e-5)
 if k.startswith('synthetic-cascade-'):check(abs(a['final_values_m3'][0][1]-47.)<1e-5)
 if 'hybrid-sub' in k:check(abs(a['rows'][-1]['outside_mask_m3'])<1e-6)
 if k=='synthetic-finite-sink-False':check(abs(a['rows'][-1]['sink_m3']-1.)<1e-9)
 if k=='synthetic-finite-sink-True':check(a['rows'][-1]['sink_m3']==0.)
for site in ('valles','hellas'):
    a=q[site+'-pruned-7.5'];check(a['state_sha256']==a['archive_state_sha256'])
    for k in ('reference','hybrid'):
      path=HERE/(site+'-'+k+'.npz');rec=q[site+('-pruned-0.46875' if k=='reference' else '-hybrid-1.875')]
      if 'rejected' in rec:check(not path.exists());continue
      f=np.load(path)['final'];check(hashlib.sha256(f.astype('<f8').tobytes()).hexdigest()==rec['state_sha256'])
out={'checks':checks,'max_errors':{k:float(v) for k,v in worst.items()},'curve_cases':120,'prune_cases':25,'random_hybrid_pairs':120,'source_model_sha256':hashlib.sha256((HERE/'model.py').read_bytes()).hexdigest()}
(HERE/'verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
