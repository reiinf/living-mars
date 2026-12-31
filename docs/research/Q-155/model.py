"""Low-M finite-Re Loth slip-corrected terminal sphere law, Q143 finite local continuation.
No radius cap beyond dimensionless support, and no global or IX integration.
"""
from pathlib import Path
import sys,importlib.util,contextlib,json,math,re,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,f):
 s=importlib.util.spec_from_file_location(name,f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
Q=load('q155_q143',D/'Q-143/model.py');legacy=Q.q114.q107.drag;vmu=Q.q114.q107.viscosity;g=Q.p.g;RCO2=Q.q114.q107.RCO2;RHO=917.;GAMMA=1.3
# Diameter Kn, explicit source convention. Q107 Kn is radius based and differs factor 2.
def slip(K):
 if not math.isfinite(K) or K<0:raise ValueError('finite nonnegative Kn')
 return 1.+K*(2.514+.8*math.exp(-.55/K)) if K>0 else 1.
def mobility(z,K,law='loth'):
 """Solve u = v / bare Stokes velocity from exact force balance; no velocity cap."""
 if not math.isfinite(z) or z<0:raise ValueError('nonnegative bare Reynolds')
 C=slip(K);b=z*C
 if law=='loth':
  # Solve normalized u in [0,1] relative to slip-corrected Stokes upper bound.
  y=brentq(lambda y:y*(1+.15*(b*y)**.687)-1.,0.,1.,xtol=5e-15) if b>0 else 1.
 elif law=='oseen':
  # First-order Oseen comparison 3 Re_d / 16; stable quadratic root.
  y=2/(1+math.sqrt(1+.75*b))
 else:raise ValueError('explicit law')
 return C*y

def drag(T,P,r,law='loth'):
 if not all(map(math.isfinite,(T,P,r))) or not 155<=T<=310 or not 20<=P<=20000 or r<.1e-6:raise ValueError('Q155 inherited sparse CO2 thermodynamic/positive radius domain')
 mu=vmu(T);rho=P/(RCO2*T);d=2*r;lam=mu/P*math.sqrt(math.pi*RCO2*T/2);K=lam/d
 # Deliberately narrower than published low-M rarefaction-dominated Re<=45 and transition range up to 10.
 # No validation of diffuse/specular accommodation on icy mineral grains, so reject high Kn rather than extrapolate.
 if K>1.:raise ValueError('Q155 restricted low-M slip/early transition Kn_d<=1')
 vs=2*g*(RHO-rho)*r*r/(9*mu);Re_s=rho*d*vs/mu;factor=mobility(Re_s,K,law);v=vs*factor;Re=rho*d*v/mu;Ma=v/math.sqrt(GAMMA*RCO2*T)
 if Re>10 or Ma>.01:raise ValueError('Q155 finite Re<=10, Mach<=.01 domain')
 if law=='oseen' and (Re>.4 or K>.01):raise ValueError('Oseen comparator continuum Re<=.4, Kn_d<=.01')
 inert=1+.15*Re**.687 if law=='loth' else 1+3*Re/16;C=slip(K);Cd=24/Re*inert/C;Fd=math.pi/8*rho*d*d*Cd*v*v;Fg=4*math.pi/3*r**3*(RHO-rho)*g
 tau=(4*math.pi/3*r**3*RHO)/(3*math.pi*mu*d/C*(1+.15*(1+.687)*Re**.687 if law=='loth' else 1+3*Re/8))
 if abs(Fd/Fg-1)>2e-13:raise ArithmeticError('terminal force residual')
 return dict(v=v,vStokes=vs,lambdaM=lam,Kn=2*K,KnD=K,slip=C,rho=rho,mu=mu,Re=Re,Mach=Ma,Cd=Cd,Fd=Fd,Fg=Fg,tau=tau,law=law,forceRelative=Fd/Fg-1)

@contextlib.contextmanager
def scoped(mode='loth'):
 # Q143 local model consumes its original Q107 drag callback. Only swap in this loaded instance.
 old=Q.q114.q107.drag
 try:Q.q114.q107.drag=(lambda T,P,r:drag(T,P,r,mode)) if mode!='legacy' else legacy;yield
 finally:Q.q114.q107.drag=old

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def compare(T,P,r):
 try:d=drag(T,P,r);new=[d[k] for k in ['v','Re','Mach','KnD','tau','forceRelative']];reason=''
 except (ValueError,ArithmeticError) as e:new=[-1.]*6;reason=str(e)
 try:l=legacy(T,P,r);old=l['v']
 except ValueError:old=-1.
 try:o=drag(T,P,r,'oseen')['v']
 except ValueError:o=-1.
 # Formal uncapped legacy constitutive algebra, diagnostic only (not the formerly accepted Q107 result).
 mu=vmu(T);rho=P/(RCO2*T);lam=mu/P*math.sqrt(math.pi*RCO2*T/2);K=lam/r;formal=2*g*(RHO-rho)*r*r/(9*mu)*(1+K*(1.246+.42*math.exp(-.87/K)))
 return [T,P,r,old,formal,*new,o],reason

def main():
 mesh,zs,*_=Q.q114.q101.inputs();qa=np.load(D/'Q-143/states.npz');q137=np.load(D/'Q-137/states.npz');J137=json.load(open(D/'Q-137/results.json'));J145=json.load(open(D/'Q-145/results.json'));arr={};compar=[];reasons=[];mapping=[]
 # Existing finite archival particle rows; no artificial mass added.
 for i,row in enumerate(qa['diagnosis']):
  T,I,N,r,Pa=row[3:8];val,why=compare(T,Pa,r);compar.append([0,i,*val]);reasons.append(why)
 # Actual *rejected* next candidate in Q145 manifest, not available full q: compare diagnostic T/P/r only.
 fails=[]
 for name,c in J145.items():
  if not isinstance(c,dict) or not c.get('failure'):continue
  msg=c['failure']['message'];match=re.search(r'r=([\d.e+-]+) T=([\d.e+-]+) P=([\d.e+-]+)',msg)
  if match:
   r,T,Pa=map(float,match.groups());val,why=compare(T,Pa,r);fails.append(dict(case=name,sourceMessage=msg,values=val,reason=why,acceptedTime=c['accepted']));print('actual Q145 rejected candidate',name,val,why,flush=True)
 arr['diagnosis']=np.array(compar)
 # Three actual local opening types; 2 former rejected Q143, two more from genuine Q137 endpoints,
 # Q145 accepted previous stage (not reconstruct rejected candidate from radius).
 inputs=[]
 for name in ['case6_dynamic','case7_dynamic']:
  hist=qa[name+'_hist'];cell=284 if name.startswith('case6') else 120;q=qa[name+'_q'][0];s=qa[name+'_s'][0];N=qa[name+'_N'][0];U=qa[name+'_U'][0];inputs.append((name,'Q-143/states.npz',cell,q,s,N,U,float(hist[0,-1]),1.))
 for key in ['q126_sol_cooled_n02','q126_seed_ice_actual_seed_n02']:
  c=next(x for x in J137['cases'] if x['key']==key);row=q137[key][-1];op=q137['openings'][c['index']];f,cell,l=map(int,op[:3]);src=str(q137['names'][f]);a=np.load(D/src);q=a['post_q'][cell].copy();s=a['post_s'][cell].copy();q[l]=q137[key+'_qfinal'];N=np.zeros(2);U=N.copy();N[l]=row[5];U[l]=row[6];inputs.append((key,'Q-137/states.npz+'+src,cell,q,s,N,U,0.,c['kwargs']['alpha']))
 for name in ['heldfast','heldslow','perifast','perislow']:
  src='Q-145/'+name+'-last.npz';a=np.load(D/src);cell=242;q=a['q'][cell];s=a['s'][cell];N=a['N'][cell,:,2];U=a['N'][cell,:,:2].sum(axis=1);Ng=float(a['Ng'][cell]);inputs.append((name,src,cell,q,s,N,U,Ng,J145[name]['alpha']))
 records=[]
 for i,(name,src,cell,q,s,N,U,Ng,alpha) in enumerate(inputs):
  arr[name+'_opening']=q.copy();arr[name+'_groundOpening']=s.copy();arr[name+'_NOpening']=N.copy();arr[name+'_UOpening']=U.copy()
  geom=Q.geometry(q);radius=Q.radii(geom,N);secondary=compare(float(geom['T'][np.argmax(radius)]),float(geom['P'][np.argmax(radius)]),float(radius.max()))
  modes=[('loth',True,50),('loth',False,50),('loth',True,25)] if name in ['case6_dynamic','heldfast'] else [('loth',True,50)]
  if name=='heldfast':modes.append(('legacy',True,50))
  for n,(mode,fall,dt) in enumerate(modes):
   key=f'{name}_{n}';origq=q.copy();origs=s.copy();orign=N.copy();origu=U.copy()
   with scoped(mode):a,reason=Q.local(q,s,N,U,zs[cell],mesh.xyz[cell],mesh.radius,alpha,1200.,float(dt),fall=fall)
   assert np.array_equal(q,origq) and np.array_equal(s,origs) and np.array_equal(N,orign) and np.array_equal(U,origu)
   h=a['hist'];F=a['flow'];rr=a['res'];rec=dict(key=key,source=src,name=name,cell=cell,law=mode,fall=fall,dt=dt,alpha=alpha,requested=1200.,accepted=float(h[-1,0]),reason=reason,initialRadius=h[0,5:7].tolist(),finalRadius=h[-1,5:7].tolist(),initialT=h[0,1:3].tolist(),finalT=h[-1,1:3].tolist(),initialIce=h[0,7:9].tolist(),finalIce=h[-1,7:9].tolist(),initialNg=Ng,groundNAdded=float(h[-1,-1]),groundNFinal=Ng+float(h[-1,-1]),fallKgM2=float(F[:,11].sum()),settleKgM2=float(F[:,5].sum()),groundVaporNet=float(F[:,-2].sum()),phaseGrowth=float(np.maximum(F[:,1:5],0.).sum()),phaseSublimated=float(np.maximum(-F[:,1:5],0.).sum()),maxResidual=np.max(abs(rr),axis=0).tolist(),openingDiagnostic=secondary[0]);records.append(rec)
   for field,v in a.items():arr[key+'_'+field]=v
   print(key,rec,flush=True)
 # Store only derived results and finite actual local columns.
 np.savez_compressed(P/'states.npz',**arr)
 out=dict(scope='restricted Loth low-M sphere drag, finite local continuation, research only',diagnosticColumns=['sourceGroup','row','T','P','r','oldQ107v','oldFormalUnboundedV','v','Re','Mach','KnD','relaxTime','forceRelative','oseenV'],diagnosisReasons=reasons,failures=fails,cases=records,sourceHashes={str(f.relative_to(D)):sha(f) for f in [D/'Q-143/model.py',D/'Q-143/states.npz',D/'Q-137/states.npz',D/'Q-107/model.py',D/'Q-145/results.json',P/'model.py',*[D/'Q-145'/f'{name}-last.npz' for name in ['heldfast','heldslow','perifast','perislow']]]})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
