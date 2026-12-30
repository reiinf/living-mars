"""Small independent Q56 energy/transport check, no full-run repetition."""
from pathlib import Path
import numpy as np,math,json,sys,hashlib
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P))
import model as m
N=0;worst={}
def check(a,k):
 global N
 N+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=float(np.max(np.abs(np.asarray(x)-np.asarray(y))));worst[k]=max(worst.get(k,0),err);check(err<=t,(k,err,t))
def rel(x,y,t,k):eq(x/max(abs(y),1),y/max(abs(y),1),t,k)
d=json.loads((P/'results.json').read_text());F=json.loads((P/'forcing.json').read_text())
for relpath,h in d['inputs'].items():check(hashlib.sha256((P.parent/relpath).read_bytes()).hexdigest()==h,'input hash')
for o in d['cases']:
 with np.load(P.parent/f"Q-53/mesh-{o['n']}.npz") as r:
  A=r['meshArea'];support=r['validSupportFraction'];W0=r['coefficientPerExactCellArea']*o['rho']*o['depth']*o['frac'];x=r['xyz'][:,2]
  check(np.all(W0[support==0]==0),'zero initially unknown')
  rel(math.fsum(A*W0),o['stockKg'],1e-14,'stock')
  # Independently integrate exact finite imposed heat across all actual days,
  # no reliance on archived total_in or q56 sun().
  en=0.
  for row in F['rows'][:o['days']]:
   a=x*math.sin(row['decl']);b=np.sqrt(1-x*x)*math.cos(row['decl']);ha=np.arccos(np.clip(-a/b,-1,1))
   I=row['S']/math.pi*(ha*a+b*np.sin(ha))
   en+=float(A@(I*support*o['heat']))*86400
  rel(en,o['energyInputJ'],1e-13,'external heat')
  T0=(210 if o['temp']=='cold' else 255)+15*np.sqrt(1-x*x);Cg=(o['rho']*o['depth']*support-W0)*800
  E0=735*o['D']*T0+W0*m.th.phase_enthalpy(T0,'ice',m.PAR)+Cg*T0
  rel(A@E0,o['initialEnergyJ'],1e-14,'initial energy')
  for h in o['history']:
   rel(h['vaporKg']+h['iceKg']+h['liquidKg'],o['stockKg'],1e-14,'global water')
  if o['mix']==0:check(o['final']['unknownSupportWaterKg']==0,'no unknown stock without transport')
  if o['spatialFinal']:
   s={k:np.asarray(v) for k,v in o['spatialFinal'].items()};T,V,I,L=[s[k] for k in ('T','V','I','L')]
   E=735*o['D']*T+V*m.th.phase_enthalpy(T,'vapour',m.PAR)+I*m.th.phase_enthalpy(np.minimum(T,m.tm),'ice',m.PAR)+L*m.th.phase_enthalpy(np.maximum(T,m.tm),'liquid',m.PAR)
   rel(A@(E+s['Eg']),o['initialEnergyJ']+en,1e-10,'independent reconstructed total energy')
   check(np.all(s['Eg'][support==0]==0),'unknown ground capacity zero')
   rel(A[support==0]@s['W'][support==0],o['final']['unknownSupportWaterKg'],1e-14,'unknown tracked transported mass')
# Independent root of atmospheric partial-pressure relation vs quadratic capacity.
for D in [636/3.71,11773.247/3.71,100.]:
 for es in [1e-4,.1,10.,600.,5000.]:
  f=lambda V:m.G*(D+V)*m.RV*V/(m.DRY_R*D+m.RV*V)-es
  z=brentq(f,0.,max(D,es/m.G)*100,xtol=1e-13)
  eq(float(m.capacity_p(D,es)),z,1e-9,'quadratic capacity')
# Actual small heldout one day, two substeps, no ground, independently
# reconstruct vapor transfer using per-edge scalar loop and exact donor enthalpy.
o=m.run(level=3,frac=.1,heat=.002,mix=.07,ground=False,sub=2,days=1)
mesh=m.geo.Mesh(3,m.RADIUS);A=mesh.area;xyz=mesh.xyz
with np.load(P.parent/'Q-53/mesh-1280.npz') as r:
 W0=r['coefficientPerExactCellArea']*80;support=r['validSupportFraction'];W=W0.copy()
T0=210+15*np.sqrt(1-xyz[:,2]**2);D=636/3.71;E=735*D*T0+W*m.th.phase_enthalpy(T0,'ice',m.PAR)
row=F['rows'][0];dt=43200;Q=.002*m.sun(xyz[:,2],row)*support;K=.07*sum(A)/320/(86400*math.sqrt(3));gross=0.
for _ in range(2):
 E+=dt*Q;T,V,I,L=m.equilibrium(D,W,E);dw=np.zeros_like(W);de=np.zeros_like(E)
 for a,b,ell in zip(mesh.l,mesh.r,mesh.length):
  angle=math.atan2(np.linalg.norm(np.cross(xyz[a],xyz[b])),np.dot(xyz[a],xyz[b]));f=dt*K*ell/(m.RADIUS*angle)*(V[a]-V[b])
  h=float(m.th.phase_enthalpy(T[a if f>=0 else b],'vapour',m.PAR))
  dw[a]-=f/A[a];dw[b]+=f/A[b];de[a]-=f*h/A[a];de[b]+=f*h/A[b];gross+=abs(f)
 W+=dw;E+=de
T,V,I,L=m.equilibrium(D,W,E);s=o['spatialFinal']
eq(W,s['W'],2e-12,'heldout scalar mass');eq(E,s['E'],1e-6,'heldout scalar enthalpy');rel(gross,o['grossMovedVaporKg'],1e-13,'heldout gross')
check(np.any(W[support==0]>0) and np.all(W0[support==0]==0),'transport only creates tracked arrival')
out=dict(checks=N,worst=worst,heldout_unknown_arrival_kg=float(A[support==0]@W[support==0]))
(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
