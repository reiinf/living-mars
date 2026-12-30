"""Independent archived terrain/ground potential, thermodynamic and angular ledgers."""
import json,math,hashlib,importlib.util,sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q77_verify_thermo',P.parent/'Q-45/thermo/thermo.py')
R=json.loads((P/'results.json').read_text());Q59=json.loads((P.parent/'Q-59/results.json').read_text())
p=th.Parameters(R=R['dryR'],cp=R['cp'],rotation=R['rotation'],Tmax=310.)
g=R['gravity'];rplanet=R['radiusM'];tm=th.TM;Cs=R['CS'];Cd=R['CD']
worst={};ncheck=0
def check(name,x,tol):
 global ncheck
 ncheck+=1;x=float(x);worst[name]=max(x,worst.get(name,0.));assert x<=tol,(name,x,tol)
def rel(x,y):return abs(x-y)/max(abs(y),1.)
def sm(a,x):return float(np.sum(a.astype(np.longdouble)*np.asarray(x,dtype=np.longdouble),dtype=np.longdouble))
def decode(q,z):
 sig,D,V,L=q[:,0],q[:,0]-q[:,5],q[:,6],q[:,7];I=q[:,5]-V-L
 check('nonnegative phase kg/m2',max(0.,-float(min(D.min(),V.min(),L.min(),I.min()))),1e-12)
 I=np.maximum(I,0.);K=.5*np.sum(q[:,1:4]**2,axis=1)/sig;H=q[:,4]-g*z*sig-K
 T=[]
 for d,v,i,l,h in zip(D,V,I,L,H):
  def f(t):
   return p.cp*d*t+v*th.phase_enthalpy(t,'vapour',p)+(i*th.phase_enthalpy(t,'ice',p) if i else 0.)+(l*th.phase_enthalpy(t,'liquid',p) if l else 0.)-h
  if i and l:tt=tm
  elif i:tt=brentq(f,155.,tm,xtol=1e-11)
  elif l:tt=brentq(f,tm,310.,xtol=1e-11)
  else:tt=(h-v*p.vapour_offset)/(p.cp*d+p.cpv*v)
  T.append(tt)
 T=np.array(T);exact=p.cp*D*T+V*th.phase_enthalpy(T,'vapour',p)+I*th.phase_enthalpy(np.minimum(T,tm),'ice',p)+L*th.phase_enthalpy(np.maximum(T,tm),'liquid',p)
 check('independent phase H J/m2',np.max(abs(exact-H)),2e-5)
 pv=g*sig*p.Rv*V/(p.R*D+p.Rv*V)
 es=np.where(T<=tm,th.psat(np.minimum(T,tm),'ice'),th.psat(np.maximum(T,tm),'liquid'))
 check('saturation excess Pa',max(0.,np.max(pv-es)),1e-6)
 if np.any(I+L>1e-8):check('mixed saturation equality Pa',np.max(abs(pv[I+L>1e-8]-es[I+L>1e-8])),1e-6)
 return T,K
def ground_decode(s):
 T=[];L=[]
 for f,e in s[:,:2]:
  ei=Cs*tm+f*th.phase_enthalpy(tm,'ice',p);el=Cs*tm+f*th.phase_enthalpy(tm,'liquid',p)
  if e<ei:t=brentq(lambda t:Cs*t+f*th.phase_enthalpy(t,'ice',p)-e,155.,tm,xtol=1e-11);l=0.
  elif e>el:t=brentq(lambda t:Cs*t+f*th.phase_enthalpy(t,'liquid',p)-e,tm,310.,xtol=1e-11);l=f
  else:t=tm;l=f*(e-ei)/(el-ei) if el>ei else 0.
  T.append(t);L.append(l)
 T=np.array(T);L=np.array(L)
 e=Cs*T+(s[:,0]-L)*th.phase_enthalpy(np.minimum(T,tm),'ice',p)+L*th.phase_enthalpy(np.maximum(T,tm),'liquid',p)
 check('surface phase exact E J/m2',np.max(abs(e-s[:,1])),2e-6)
 return T,L
for f,h in R['inputs'].items():check('input hash',int(hashlib.sha256((P.parent/f).read_bytes()).hexdigest()!=h),0)
for f,h in R['codeSha256'].items():check('own code hash',int(hashlib.sha256((P/f).read_bytes()).hexdigest()!=h),0)
archive=P/R['spatialArchive']['file'];check('NPZ SHA256',int(hashlib.sha256(archive.read_bytes()).hexdigest()!=R['spatialArchive']['sha256']),0)
npz=np.load(archive,allow_pickle=False);seen=set()
with np.load(P.parent/'Q-53/mesh-320.npz') as src,np.load(P.parent/'Q-59/terrain-320.npz') as terr:
 a=src['meshArea'].copy();xyz=src['xyz'].copy();sup=src['validSupportFraction'].copy();coeff=src['coefficientPerExactCellArea'].copy()
 dfields=terr['dryMassKgM2'].copy();assert np.array_equal(a,terr['meshArea']) and np.array_equal(xyz,terr['xyz'])
base=p.rotation*rplanet**2*(xyz[:,0]**2+xyz[:,1]**2)
def atmosphereJ(q):return base*q[:,0]+rplanet*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1])
def book(q,s,z,wall):
 return np.array([sm(a,q[:,0]-q[:,5]),sm(a,q[:,5]+s[:,0]),sm(a,q[:,4]+s[:,1]+s[:,2]+g*z*s[:,0]),sm(a,atmosphereJ(q)+base*s[:,0]+s[:,3]+wall)])
for c in R['cases']:
 x={}
 for name,v in c['spatial'].items():
  key=v['key'];seen.add(key);x[name]=npz[key]
  check('spatial raw SHA',int(hashlib.sha256(x[name].tobytes()).hexdigest()!=v['rawSha256']),0)
  check('spatial shape/dtype',int(list(x[name].shape)!=v['shape'] or x[name].dtype.str!=v['dtype']),0)
 q,s,q0,s0,z,wall=[x[k] for k in ('q','s','q0','s0','z','wallJ')]
 j=1 if c['scenario']=='warm' else 0;ref=Q59['sourceGrid'][j];D0=dfields[j];W0=coeff*1600*.5*c['wfrac']
 z0=-ref['Hm']*np.log(g*D0/ref['referenceSeaLevelPa'])
 check('effective terrain exact m',np.max(abs(z-z0)),0.)
 check('initial Q59 dry kg/m2',np.max(abs(q0[:,0]-D0)),0.)
 check('initial zero atm water and momentum',np.max(abs(q0[:,[1,2,3,5,6,7]])),0.)
 check('initial Q53 W kg/m2',np.max(abs(s0[:,0]-W0)),1e-14)
 check('support mask',np.max(abs(x['support']-sup)),0.)
 b0=book(q0,s0,z,np.zeros(len(a)));b=book(q,s,z,wall)
 for k,name in enumerate(('dry','water','totalE','totalJ')):
  check('global '+name,rel(b[k],b0[k]),1e-12)
  check('initial '+name,rel(b0[k],c['initialBook'][k]),1e-13)
  check('final '+name,rel(b[k],c['finalBook'][k]),1e-13)
 T,K=decode(q,z);Tg,Lg=ground_decode(s)
 check('air T minimum',abs(T.min()-c['final']['minTK']),1e-8)
 check('air T maximum',abs(T.max()-c['final']['maxTK']),1e-8)
 check('surface min T',abs(Tg.min()-c['final']['surfaceMinTK']),1e-8)
 check('kinetic energy',rel(sm(a,K),c['final']['kineticJ']),1e-11)
 u=q[:,1:4]/q[:,0,None]
 check('momentum tangent',np.max(abs(np.sum(u*xyz,axis=1))),1e-10)
 check('rms wind',abs(math.sqrt(sm(a,np.sum(u*u,axis=1))/a.sum())-c['final']['rmsWind']),1e-10)
 for name in ('evaporated','deposited','ice_settled','liquid_settled','net','adv','H','G','relJsource'):
  check('source sum '+name,rel(sm(a,x['src_'+name]),c['flows'][name]),1e-10)
 expected=np.column_stack((x['src_net'],x['src_adv']-x['src_H']-x['src_G'],x['src_G'],x['src_relJsource']))
 err=np.max(abs(s-s0-expected),axis=0)
 for k,name in enumerate(('water','thermal','deep','relative J')):
  check('local ground ledger '+name,err[k],1e-5 if k in (1,2) else 1e-8)
 check('potential transfer',rel(sm(a,g*z*x['src_net']),c['flows']['potentialSource']),1e-13)
 check('base axial source',rel(sm(a,base*x['src_net']),c['flows']['baseJsource']),1e-13)
 # Share of atmospheric energy and absolute axial momentum transferred by
 # surface source; terrain torque is separate external-to-air exchange.
 atmW=sm(a,q[:,5]-q0[:,5]);atmE=sm(a,q[:,4]-q0[:,4]);atmJ=sm(a,atmosphereJ(q)-atmosphereJ(q0))
 Wsrc=-sm(a,x['src_net']);Esrc=-sm(a,x['src_adv']+g*z*x['src_net']-x['src_H']);Jsrc=-sm(a,base*x['src_net']+x['src_relJsource'])
 check('atmos W source ledger',abs(atmW-Wsrc)/max(1.,abs(b0[1])),1e-12)
 check('atmos E source ledger',abs(atmE-Esrc)/abs(b0[2]),1e-12)
 check('atmos J source plus terrain',abs(atmJ-Jsrc-c['terrainTorqueFromQ66'])/abs(b0[3]),1e-12)
 check('terrain torque wall ledger',abs(sm(a,wall)+c['terrainTorqueFromQ66'])/abs(b0[3]),1e-12)
 check('unknown source initial zero',np.max(abs(s0[sup==0,0])),0.)
 if not c['dynamics']:check('unknown no transport stays zero',np.max(abs((q[:,5]+s[:,0])[sup==0])),0.)
 check('actual shared flux scatter',c['stats']['maxSharedScatterRelative'],1e-10)
 if c['stats']['entropyMin'] is not None:check('actual guarded entropy lower',max(0.,-c['stats']['entropyMin']),2e-12)
check('all archived arrays',int(seen!=set(npz.files)),0)
print(json.dumps(dict(assertions=ncheck,maxErrors=worst),indent=2))
