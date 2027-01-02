"""Independent checks: archived checkpoints, finite geometry, total/tile
stocks and shared face enthalpy, root solve of accepted/rejected joint network.
Does not import Q290 model or use its Picard iteration."""
from pathlib import Path
import hashlib,json,numpy as np,math,re
from scipy.optimize import root
P=Path(__file__).resolve().parent;D=P.parent
G=np.longdouble(3.71);OMEGA=np.longdouble(7.088e-5);KEYS=('Q','S','TD','y','T')
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
base=D/'Q-188/large_hot.npz';orig=np.load(base);metadata=next(r for j in (D/'Q-188').glob('results-*.json')for r in json.loads(j.read_text())['cases']if r['label']=='large_hot');src0=metadata['source'];assert sha(base)==metadata['archiveSHA'];cell=metadata['cell'];parent=D/'Q-170'/f"{metadata['sourceArchive']}.npz";par=np.load(parent);A=np.longdouble(par['A'][cell]);z=np.longdouble(par['z'][cell]);xyz=par['xyz'][cell].astype(np.longdouble);rf=OMEGA*np.longdouble(par['poreRF2'][cell]);radius=np.sqrt(np.longdouble(par['poreRF2'][cell])/sum(xyz[:2]**2));N=0

def chk(ok,msg):
 global N;N+=np.asarray(ok).size
 if not np.all(ok):raise AssertionError(msg)

def ledger(st,cap):
 Q,S,TD,y,T=st;q=Q[0].astype(np.longdouble);s=S[0].astype(np.longdouble);p=y.astype(np.longdouble);ms=q[:,0];wm=q[:,5];mass=np.sum(ms)+s[0]+p[0]+p[1];ke=np.sum(np.sum(q[:,1:4]**2,axis=1)/(2*ms));geo=G*z*mass;U=sum(cap.astype(np.longdouble)*T.astype(np.longdouble));parts=np.array([U,s[2],s[1],p[2],np.sum(q[:,4])-ke,ke,geo],np.longdouble);J=rf*mass+radius*(xyz[0]*np.sum(q[:,2])-xyz[1]*np.sum(q[:,1]))+s[3]
 return parts,np.array([np.sum(ms-wm)+p[0],np.sum(wm)+s[0]+p[1],sum(parts),J],np.longdouble)

# Independent polynomial primitive from pinned Q202 solid Mg2SiO4 shape.
A0,B0,C0,D0,E0=140.8749,47.15201,-12.22770,1.721771,-3.147210
def cp(t):u=t/1000.;return A0+B0*u+C0*u*u+D0*u**3+E0/u**2
def h(T):
 t=np.asarray(T,float);u=np.maximum(t,310.)/1000.;a=.310
 integral=1000*(A0*(u-a)+B0*(u*u-a*a)/2+C0*(u**3-a**3)/3+D0*(u**4-a**4)/4-E0*(1/u-1/a))
 return np.where(t<=310.,t,310.+integral/cp(310.))

def independent_network(old,oldsrc,ts,td,T,C,K,cap,idx,Kc,Ki,dt):
 n=len(C);d=C*(h(td)-h(old));s=cap*(T-oldsrc);fs=dt*K*(np.r_[ts,td[:-1]]-td);ex=fs-np.r_[fs[1:],0.];
 if len(T):
  f=dt*np.r_[Kc,np.full(len(T)-1,Ki)]*(T-np.r_[td[idx],T[:-1]]);ex[idx]+=f[0];exs=-f+np.r_[f[1:],0.]
 else:f=np.zeros(0);exs=np.zeros(0)
 return np.r_[d,s],np.r_[ex,exs],fs,f

def ice_h(t):
 lat=lambda t:461.5*(5723.265+3.53068*t-.00728332*t*t)
 return 1871.5*(t-180.)+270000.+lat(180.)-lat(t)
def oracle(old,oldsrc,ts,C,K,cap,idx,Kc,Ki,dt,H,W):
 n=len(C);scale=np.r_[40000.,C,cap];chk(155.<=ts<273.16,'cold surface oracle branch')
 def fun(t):
  d,e,fs,f=independent_network(old,oldsrc,t[0],t[1:n+1],t[n+1:],C,K,cap,idx,Kc,Ki,dt);surf=40000.*t[0]+W*ice_h(t[0])+fs[0]-H;return np.r_[surf,d-e]/scale
 r=root(fun,np.r_[ts,old,oldsrc]);chk(r.success or np.max(abs(fun(r.x)))<1e-8,'independent simultaneous root');chk(max(abs(fun(r.x)))<1e-8,'joint oracle residual');chk(abs(r.x[0]-ts)<2e-7,'independent surface enthalpy root');return r.x[1:]

def full():
 results={};maxs={k:0. for k in ('parts','fullE','tileE','water','dry','J','network','source','pore','native','oracle')}
 for f in sorted(P.glob('*.json')):
  if f.name in ('verification.json','contact-results.json','summary.json'):continue
  R=json.loads(f.read_text());name=R['name'];file=P/R['file'];chk(sha(file)==R['sha'],'result SHA');B=np.load(file);w=B['weights'].astype(np.longdouble);n=R['steps'];nTile=len(w);o=R['origin'];C=[B[f'Cdeep{i}']for i in range(nTile)];K=[B[f'K{i}']for i in range(nTile)];cap=[B[f'cap{i}']for i in range(nTile)];sources=R['sources'];prev=[tuple(B[f'initial{k}{i}']for k in KEYS)for i in range(nTile)]
  chk(abs(sum(w)-1)<1e-14,'same physical area');chk(abs(sum(w[i]*sum(cap[i])for i in range(nTile))-(sum(src0['cap'])if cap[0].size else 0))<1e-8,'same total source heat capacity');
  for i in range(nTile):chk(abs(sum(C[i])-sum(par['Cdeep']))<1e-8,'same dry heat capacity')
  if o['kind'].startswith('actual'):
   oldf=D/'Q-282'/f"{o['parent']}.npz";chk(sha(oldf)==o['parentSHA'],'actual parent SHA');Z=np.load(oldf)
   for i in range(nTile):
    for k,st in zip(KEYS,prev[i]):chk(np.array_equal(st,Z[k+str(i)][o['parentSteps']-1]),'exact checkpoint '+k)
   chk(float(B['records'][:,0].sum())==1200.,'same rejected interval');chk(abs(B['records'][0,1]-B['records'][0,0]/2-o['start'])<1e-10,'same start');chk(abs(B['records'][-1,1]+B['records'][-1,0]/2-o['start']-1200)<1e-10,'same end')
   if R['mode']=='split' and len(B['records'])==1:chk(n==0 and R['failure']['atomic'] and R['failure']['error']==o['parentPriorGuard'],'archived split rejection exact')
  else:
   for i in range(nTile):
    for k,st in zip(KEYS[:4],prev[i]):ref=orig[k]if k!='TD'else np.repeat(orig[k],o['refine'],axis=1);chk(np.array_equal(st,ref),'same initial '+k)
    chk(np.array_equal(prev[i][-1],orig['T'])if cap[i].size else prev[i][-1].size==0,'same source T')
   chk(np.array_equal(B['records'],orig['records'][:len(B['records'])]),'actual archive forcing')
   if o['refine']>1:
    dz0=par['dz'];dz=np.r_[dz0[0],np.repeat(dz0[1:]/o['refine'],o['refine'])];lam=par['lambda_'][cell]
    for i in range(nTile):chk(abs(K[i]-lam/(.5*(dz[:-1]+dz[1:])))<1e-14,'harmonic physical faces')
    chk(abs(sources[0]['connect']-src0['fraction']/o['f']/(.5*dz[-1]/lam+.5*src0['depth']/src0['n']/src0['k']))<1e-14,'same planar interface conductance')
  old=[ledger(st,cap[i])for i,st in enumerate(prev)];opening=sum(w[i]*old[i][1]for i in range(nTile));cum=np.longdouble(0.);oracles=0
  for j in range(n):
   st=[tuple(B[f'{k}{i}'][j]for k in KEYS)for i in range(nTile)];new=[ledger(s,cap[i])for i,s in enumerate(st)];parts=sum(w[i]*new[i][0]for i in range(nTile));pe=float(max(abs(parts-B['parts'][j])));maxs['parts']=max(maxs['parts'],pe);chk(pe<6e-7,'exact parts')
   dt=B['records'][j,0];ex=B['mixPacket'][j].sum(axis=(0,1))
   for i in range(nTile):
    sg=(-1 if i==0 else 1)*ex;de=new[i][1]-old[i][1];errs=np.array([w[i]*de[0]+sg[5],w[i]*de[1]-sg[5],w[i]*(de[2]-B['tileTOA'][j,i])-sg[4],w[i]*de[3]-radius*(xyz[0]*sg[2]-xyz[1]*sg[1])]);
    for key,val,lim in zip(('dry','water','tileE','J'),abs(errs),(3e-9,3e-12,8e-6,1e-2)):maxs[key]=max(maxs[key],float(val));chk(val<lim,(name,j,key,val))
    po=abs(float(st[i][3][2]-prev[i][3][2]-B['poreHeat'][j,i]));maxs['pore']=max(maxs['pore'],po);chk(po<3e-7,'pore heat')
    v=abs(float(old[i][0][0]-new[i][0][0]-B['sourceOut'][j,i]));maxs['source']=max(maxs['source'],v);chk(v<2e-6,'finite source debit')
    chk(st[i][2]<=350.,'unchanged dry guard');chk(st[i][2]>=155.,'lower dry');chk(B['diag'][j,i,2:4]==0,'zero liquid')
    if R['mode']=='joint':
     ts=B['surfaceT'+str(i)][j];s=sources[i];idx=int(s['index']);oldD=prev[i][2][0];oldT=prev[i][-1];td=st[i][2][0];T=st[i][-1];dn,en,fs,fq=independent_network(oldD,oldT,ts,td,T,C[i],K[i],cap[i],idx,s['connect'],s['internal'],dt)
     v=float(max(abs(dn-en)));maxs['network']=max(maxs['network'],v);chk(v<2e-5,'independent jointly conservative nodes');chk(abs(fs-B['soilFlux'+str(i)][j])<2e-7,'independent soil faces');chk(abs(fq-B['sourceFlux'+str(i)][j])<2e-7,'independent source faces');chk(abs(B['preSurfaceH'+str(i)][j]-fs[0]-B['H'+str(i)][j])<2e-6,'finite surface enthalpy')
     chk(abs(B['ASR'+str(i)][j]-B['OLR'+str(i)][j]-B['tileTOA'][j,i])<2e-6,'actual TOA')
     if j in (0,n-1):
      root1=oracle(oldD,oldT,ts,C[i],K[i],cap[i],idx,s['connect'],s['internal'],dt,B['preSurfaceH'+str(i)][j],B['preSurfaceW'+str(i)][j]);v=float(max(abs(root1-np.r_[td,T])));maxs['oracle']=max(maxs['oracle'],v);chk(v<2e-7,'independent joint source root');oracles+=1
   cum+=B['toa'][j];de=sum(w[i]*new[i][1]for i in range(nTile))-opening;de[2]-=cum;maxs['fullE']=max(maxs['fullE'],abs(float(de[2])));chk(abs(de[2])<2e-5,'combined E');chk(abs(de[0])<2e-9,'combined dry');chk(abs(de[1])<2e-12,'combined water');chk(abs(de[3])<.02,'combined J');old=new;prev=st
  if R['failure']:
   chk(R['failure']['atomic'] and R['failure']['step']==n,'atomic final rejected attempt')
   chk(np.array_equal(R['failure']['record'],B['records'][n]),'actual rejected record')
  if R['failure'] and R['failure']['probe'] is not None:
   pr=R['failure']['probe'];chk(np.array_equal(pr['oldDry'],prev[0][2][0]),'rejected input old dry');chk(np.array_equal(pr['oldSource'],prev[0][-1]),'rejected input original source');chk(np.array_equal(pr['C'],C[0]) and np.array_equal(pr['K'],K[0]) and np.array_equal(pr['cap'],cap[0]),'rejected geometry same');chk(pr['index']==sources[0]['index'] and pr['contact']==sources[0]['connect'] and pr['internal']==sources[0]['internal'],'rejected contact same');chk(abs(max(pr['trialDry'])-float(re.search(r'trial=([0-9.]+)K',R['failure']['error'])[1]))<1e-8,'reported exact trial temperature');rt=oracle(np.array(pr['oldDry']),np.array(pr['oldSource']),pr['ts'],np.array(pr['C']),np.array(pr['K']),np.array(pr['cap']),pr['index'],pr['contact'],pr['internal'],pr['dt'],pr['H'],pr['W']);v=float(max(abs(rt-np.r_[pr['trialDry'],pr['trialSource']])));maxs['oracle']=max(maxs['oracle'],v);chk(v<2e-7,'independent rejected joint trial');chk(max(rt[:len(pr['C'])])>350,'actual material guard not raised');oracles+=1
  if name=='no-source-joint':
   z0=np.load(D/'Q-282/full-none.npz');
   for k in KEYS[:-1]:
    err=float(max(abs(B[k+'0']-z0[k+'0'][:n]).ravel()));maxs['native']=max(maxs['native'],err);chk(err<2e-6,'native zero-source equivalence')
  results[name]=dict(rows=n,failure=R['failure']['error']if R['failure'] else None,rootOracles=oracles,checks=N)
 rr=dict(totalChecks=N,maxResidual=maxs,cases=results,openingSHA=sha(base),parentSHA=sha(parent));(P/'verification.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print(json.dumps(rr,indent=2))
if __name__=='__main__':full()
