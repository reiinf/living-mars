"""Independent stock and equal-parcel accounting from actual binary rows.
No Q282 model/step or Q260 part functions imported. Archive provenance and
actual parent row parity checked directly; independently solves rejected
source temperature using simultaneous enthalpy residual equations.
"""
from pathlib import Path
import hashlib,json,numpy as np,math,re
from scipy.optimize import root
P=Path(__file__).resolve().parent;D=P.parent
G=np.longdouble(3.71);OMEGA=np.longdouble(7.088e-5);KEYS=('Q','S','TD','y','T')
def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
base=D/'Q-188/large_hot.npz'; opening=np.load(base)
metadata=next(r for j in (D/'Q-188').glob('results-*.json')for r in json.loads(j.read_text())['cases']if r['label']=='large_hot');src=metadata['source'];assert sha(base)==metadata['archiveSHA'];cell=metadata['cell']
parent=D/'Q-170'/f"{metadata['sourceArchive']}.npz"; par=np.load(parent);A=np.longdouble(par['A'][cell]);z=np.longdouble(par['z'][cell]);xyz=par['xyz'][cell].astype(np.longdouble);rf=OMEGA*np.longdouble(par['poreRF2'][cell]);radius=np.sqrt(np.longdouble(par['poreRF2'][cell])/sum(xyz[:2]**2))
cap=np.array(src['cap'],np.longdouble);N=0

def chk(ok,msg):
 global N;N+=np.asarray(ok).size
 if not np.all(ok):raise AssertionError(msg)

def ledger(Q,S,TD,y,T,f,active):
 q=Q[0].astype(np.longdouble);s=S[0].astype(np.longdouble);p=y.astype(np.longdouble);ms=q[:,0];wm=q[:,5];m=np.sum(ms)+s[0]+p[0]+p[1];ke=np.sum(np.sum(q[:,1:4]**2,axis=1)/(2*ms));geo=G*z*m
 U=np.sum(cap*T.astype(np.longdouble))/f if active else np.longdouble(0.)
 e=np.array([U,s[2],s[1],p[2],np.sum(q[:,4])-ke,ke,geo],np.longdouble)
 J=rf*m+radius*(xyz[0]*np.sum(q[:,2])-xyz[1]*np.sum(q[:,1]))+s[3]
 b=np.array([np.sum(ms-wm)+p[0],np.sum(wm)+s[0]+p[1],sum(e),J],np.longdouble)
 return e,b

def parcel(H,C,weights,dt,tau):
 M=weights[0]*H[:,0];K=weights[1]*C[:,0]
 F=M*K/(M+K)*(1 if tau==0 else -math.expm1(-dt/tau));X=F[:,None]*(H[:,:6]/H[:,0,None]-C[:,:6]/C[:,0,None]);X[:,0]=0.
 return X,F,np.array([M,K])

def trial_source(Tsoil,Ts,idx,frac,dt):
 # Simultaneous nonlinear enthalpy residual using independent root, not
 # Q202 Picard/secant iteration. Use polynomial integral explicitly.
 Cg=float(par['Cdeep'][idx]);c=np.r_[Cg,np.array(src['cap'])/frac];o=np.r_[Tsoil,Ts];K=np.r_[src['connect']/frac,np.full(3,src['internal']/frac)]
 A0,B,C,D4,E=140.8749,47.15201,-12.22770,1.721771,-3.147210
 def cp(t):u=t/1000;return A0+B*u+C*u*u+D4*u**3+E/u**2
 def inte(t):u=t/1000;return 1000*(A0*u+B*u*u/2+C*u**3/3+D4*u**4/4-E/u)
 def h(t):return t if t<=310 else 310+(inte(t)-inte(310))/cp(310)
 def residual(v):
  delta=c*(v-o);delta[0]=Cg*(h(v[0])-h(o[0]));F=dt*K*(v[1:]-v[:-1]);return (delta-np.r_[F[0],F[1:]-F[:-1],-F[-1]])/c
 r=root(residual,o);chk(r.success or np.max(abs(residual(r.x)))<1e-8,'source oracle root');chk(np.max(abs(residual(r.x)))<1e-8,'source oracle residual');return r.x[0]

def tests():
 results={};maxs={k:0. for k in ('parts','totalE','tileE','water','dry','J','packet','native','source','pore')}
 for f in sorted(P.glob('*.json')):
  if f.name in ('verification.json','summary.json','restart-verification.json'):continue
  R=json.loads(f.read_text()); label=R['name']; file=P/R['file'];chk(sha(file)==R['sha'],label+' pin');B=np.load(file);f0=R['f'];w=B['weights'].astype(np.longdouble);n=R['steps'];nTile=len(w);tau=R['tau_s'];active=R['source'];idx=R['index'];
  for pin in R['archivePins']:chk(sha(D/f"Q-{pin['Q']}"/f"{pin['label']}.npz")==pin['sha'],pin)
  for i in range(nTile):
   for k in KEYS[:-1]:chk(np.array_equal(B[f'initial{k}{i}'],opening[k]),f'initial unchanged {label} {k} {i}')
   t=B[f'initialT{i}'];chk(np.array_equal(t,opening['T'])if active and i==0 else t.size==0,'source initial')
  chk(abs(sum(w)-1)<1e-15,'area unity');chk(abs(w[0]*A*src['fraction']/f0-src['area'])<1e-8,'physical contact area')
  prev=[tuple(B[f'initial{k}{i}']for k in KEYS)for i in range(nTile)];old=[ledger(*st,f0,active and i==0)for i,st in enumerate(prev)];original=sum(w[i]*old[i][1] for i in range(nTile));cum=np.longdouble(0)
  chk(np.max(abs(sum(w[i]*old[i][0]for i in range(nTile))-B['initialParts']))<6e-7,'initial parts independent')
  chk(np.array_equal(B['record'],opening['records'][:n]),'true archive timestamps');chk(np.array_equal(B['t'],np.cumsum(B['record'][:,0])),'elapsed');
  mixing=(nTile==2 and tau!='none');tau0=0.;peakTrial=None
  for j in range(n):
   st=[tuple(B[f'{k}{i}'][j]for k in KEYS)for i in range(nTile)];new=[ledger(*s,f0,active and i==0)for i,s in enumerate(st)];parts=sum(w[i]*new[i][0]for i in range(nTile));err=float(max(abs(parts-B['parts'][j])));maxs['parts']=max(err,maxs['parts']);chk(err<6e-7,'parts')
   if mixing:
    h,c=prev[0][0][0],prev[1][0][0];dt=B['record'][j,0]/2
    for step in (0,1):
     if step:
      # Independently undo last conservative update using actual postmix rows.
      h=st[0][0][0].astype(np.longdouble).copy();c=st[1][0][0].astype(np.longdouble).copy();h[:,:6]+=B['mixPacket'][j,step]/w[0];c[:,:6]-=B['mixPacket'][j,step]/w[1]
     pk,F,M=parcel(h,c,w,dt,tau)
     pe=float(np.max(abs(B['mixPacket'][j,step]-pk)));maxs['packet']=max(maxs['packet'],pe);chk(pe<3e-7,'independent parcel')
     chk(abs(F-B['mixMass'][j,step])<2e-10,'exchange mass');chk(abs(M-B['donorMass'][j,step])<2e-10,'donor mass');chk((F>=0)&(F<np.min(M,axis=0)),'donors')
    if tau==0:
     h=st[0][0][0];c=st[1][0][0];chk(abs(h[:,:6]/h[:,0,None]-c[:,:6]/c[:,0,None])<1e-8,'complete mixture specific fields')
   else:chk(B['mixPacket'][j]==0,'zero exchange');chk(B['mixMass'][j]==0,'zero mass')
   for i in range(nTile):
    q=st[i][0][0];chk(q[:,0]>q[:,5],'dry stock');chk(q[:,5]>=0,'water stock');chk(q[:,6]>=-1e-13,'vapor stock');chk(q[:,7]>=-1e-13,'liquid stock');chk(q[:,5]-q[:,6]-q[:,7]>=-1e-12,'ice stock')
    de=new[i][1]-old[i][1];sx=(-1 if i==0 else 1);ex=B['mixPacket'][j].sum(axis=(0,1));sg=sx*ex
    # Per-tile mass, energy and momentum ledger with actual equal parcel. No net total mass.
    errs=np.array([w[i]*de[0]+sg[5],w[i]*de[1]-sg[5],w[i]*(de[2]-B['tileToa'][j,i])-sg[4],w[i]*de[3]-radius*(xyz[0]*sg[2]-xyz[1]*sg[1])]);
    for key,val,lim in zip(('dry','water','tileE','J'),abs(errs),(2e-9,3e-12,8e-6,1e-2)):
      maxs[key]=max(maxs[key],float(val));chk(val<lim,(label,j,key,val))
    po=abs(float(st[i][3][2]-prev[i][3][2]-B['poreHeat'][j,i]));maxs['pore']=max(maxs['pore'],po);chk(po<3e-7,'pore heat')
    # old/new source energies and source flux are per-tile area, unweighted.
    sv=abs(float(old[i][0][0]-new[i][0][0]-B['sourceOut'][j,i]))
    maxs['source']=max(maxs['source'],sv);chk(sv<2e-6,'finite source')
   cum+=B['toa'][j];de=sum(w[i]*new[i][1]for i in range(nTile))-original;de[2]-=cum;maxs['totalE']=max(maxs['totalE'],abs(float(de[2])));chk(abs(de[2])<2e-5,'global energy');chk(abs(de[0])<2e-9,'global dry');chk(abs(de[1])<2e-12,'global water');chk(abs(de[3])<.02,'global J')
   chk(B['diag'][j,:,2]==0,'no accepted surface liquid');chk(B['diag'][j,:,4]==0,'no accepted pore liquid');chk(B['diag'][j,:,8:13]<=350,'accepted soil domain')
   prev=st; old=new
  if R['failure'] and 'dry analogue outside' in R['failure']['error']:
   # Source-first Q202 trial should independently reproduce rejected max
   # when the contact node itself is the reported offending node.
   trial=trial_source(float(st[0][2][0,idx]),st[0][-1],idx,f0,R['failure']['record'][0]);text=float(re.search(r'trial=([0-9.]+)K',R['failure']['error'])[1]);peakTrial=trial
   if trial>350:chk(abs(trial-text)<1e-6,'independent rejected contact solve')
  reference=None
  if f0==1. and label in ('full-shallow','full-deep','full-none'):
   if label=='full-shallow':F=np.load(D/'Q-214/shallow-00.npz');reference={k:F[k][:n]for k in KEYS}
   else:F=np.load(D/'Q-188'/('large_hot.npz'if active else 'none.npz'));reference={k:F['steps_'+k][:n]for k in KEYS}
   dif=[]
   for k in KEYS:
    a=B[k+'0'];r=reference[k];d=float(np.max(abs(a-r)))if a.size else 0.;dif.append(d);maxs['native']=max(maxs['native'],d);chk(d<({'Q':2e-6,'S':2e-6,'TD':2e-9,'y':2e-7,'T':2e-9}[k]),'native full-footprint numeric '+label+k)
  if not active and nTile==2:
   F=np.load(D/'Q-188/none.npz');diff=[]
   for i in range(nTile):
    for k in KEYS[:-1]:
     v=B[k+str(i)];ref=F['steps_'+k][:n];d=float(np.max(abs(v-ref)));diff.append(d);chk(d<2e-6,'split no-source parity');maxs['native']=max(maxs['native'],d)
  results[label]=dict(rows=n,independentTrialSourceK=peakTrial,sourceOut=R['sourceDelivered'],failure=R['failure'],nativeReferenceChecked=reference is not None,checks=N)
 data=dict(cases=results,totalChecks=N,maxResidual=maxs,parentSHA=sha(parent),openingSHA=sha(base),independent=True)
 (P/'verification.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':tests()
