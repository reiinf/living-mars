"""Equal initial finite source, two contact depths; exact Q188→194→202→208 clock."""
from pathlib import Path
import importlib.util,sys,json,argparse,hashlib,numpy as np
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q214_q202',D/'Q-202/model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
q=m.q;q182=m.q182;g=m.g;p=m.p;SOL=m.SOL;original_transfer=m.transfer
KEYS=('Q','S','TD','y','T')
SCOPES=[(188,'large_hot','none',10.),(194,'high','none',60.),(202,'mineral','none',60.),(208,'mineral','none',60.)]

def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(qn,label):
 f=D/f'Q-{qn}'/f'{label}.npz'
 if qn in (188,194):
  rr=next(r for j in (D/f'Q-{qn}').glob('results-*.json')for r in json.loads(j.read_text())['cases'] if r['label']==label)
 else: rr=json.loads((D/f'Q-{qn}'/f'results-{label}.json').read_text())
 assert sha(f)==rr['archiveSHA'],f
 with np.load(f) as a: return {k:a[k] for k in a.files},rr

def opening(index):
 a,rr=read(188,'large_hot');x,Q,S,TD,y=m.q182.opening(rr['sourceArchive'],rr['cell']);src=rr['source'].copy()
 for k in ('cap','T'):src[k]=np.array(src[k],float)
 T=src['T'].copy();state=[Q,S,TD,y,T]
 for k,v in zip(KEYS,state):assert np.array_equal(a[k],v),k
 dz=np.load(D/'Q-170'/f'{x["source"]}.npz')['dz']
 src['index']=int(index);src['depthCenter']=float(dz[:index+1].sum()+.5*dz[index+1])
 assert np.all(x['Cdeep']==x['Cdeep'][-1]) and abs(dz[index+1]-src['bottomDz'])<1e-14
 return x,state,src

def transfer(TD,S,T,src,x,dt,mode):
 k=src['index'];last=TD.shape[1]-1
 if k==last:return original_transfer(TD,S,T,src,x,dt,mode)
 # Equal heat capacity and cell thickness: permute only during single shared source/receiver solve.
 tmp=TD.copy();tmp[:,[k,last]]=tmp[:,[last,k]]
 u,s,t,F,err,pair=original_transfer(tmp,S,T,src,x,dt,mode)
 u[:,[k,last]]=u[:,[last,k]];s[:,2]=m.h(u,mode)@x['Cdeep']
 return u,s,t,F,err,pair

def step(state,src,x,rec,micro):
 m.transfer=transfer
 try:return m.step(*state,src,x,rec,'mineral',min(micro,rec[0]))
 finally:m.transfer=original_transfer

def chain():
 # Exact accepted archive timeline; none has longer Q194 than high, use identical accepted prefix.
 refs=[];none=[];records=[];micro=[];scopeids=[];hashes=[]
 prev=None;prev0=None
 for qn,l,n,u in SCOPES:
  a,r=read(qn,l);b,rb=read(qn,n);N=len(a['records'])
  assert np.array_equal(a['records'],b['records'][:N])
  if prev is not None:
   for k in KEYS:assert np.array_equal(a[k],prev['steps_'+k][-1]),(qn,k,'reference continuity')
   for k in KEYS:assert np.array_equal(b[k],prev0['steps_'+k][len(prev['records'])-1]),(qn,k,'none continuity')
  prev=a;prev0=b
  refs.append(a);none.append(b);records.extend(a['records']);micro.extend([u]*N);scopeids.extend([qn]*N)
  hashes.extend([dict(Q=qn,label=l,sha=r['archiveSHA']),dict(Q=qn,label=n,sha=rb['archiveSHA'])])
 return refs,none,np.array(records),np.array(micro),np.array(scopeids),hashes

def decode(state,x):
 Q,S,TD,y,T=state;ts,bulk,L=g.surface_decode(S,p,q182.CS,q182.CD);geo=q182.atm.geometry(Q,x['z'],p)[1];ph=q182.phase(y,x['V'])
 return np.r_[ts[0],bulk[0],L[0],ph,geo['Pb'][0],geo['T'][0],Q[:,:,5].sum(),S[0,0],TD[0]]

def run(label,index):
 x,state,src=opening(index);refs,none,records,micros,scopes,hashes=chain();start=x['tstart'];E0=q.total(*state[:2],state[3],state[4],src,x);hist=[];rows=[];files=[];t=0.;source=np.longdouble(0.);toa=np.longdouble(0.);failure=None
 orig=[a.copy() for a in state];A=float(x['m'].area[0]);initial=float(src['cap']@(state[-1]-src['Tref']))
 def flush():
  if not rows:return
  i=len(files);f=P/f'{label}-{i:02d}.npz';np.savez_compressed(f,**{k:np.array([r[k] for r in rows])for k in rows[0]});files.append(dict(file=f.name,sha=sha(f),n=len(rows)));rows.clear()
 for j,(rec,micro,scope) in enumerate(zip(records,micros,scopes)):
  before=[a.copy()for a in state]
  assert abs(start+t+rec[0]/2-rec[1])<1e-8
  try:*new,st=step(state,src,x,rec,micro)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in zip(before,state));failure=dict(step=j,elapsed=t,scope=int(scope),error=str(e),inputUnchanged=True,trialRecord=rec.tolist(),micro=float(micro));break
  state=new;t+=rec[0];toa+=np.longdouble(st['toa']);source+=np.longdouble(st['sourceFlux'][0]);E=q.total(*state[:2],state[3],state[4],src,x);res=E-E0;res[2]-=toa
  if np.max(abs(res)/np.maximum(1.,abs(E0)))>2e-10:raise ArithmeticError('cumulative energy')
  H=np.r_[t,st['toa'],st['sourceFlux'][0],float(source),float(toa),float((state[-1]-src['Tref'])@src['cap']),decode(state,x),np.asarray(res,float)]
  rows.append(dict(**{k:v.copy()for k,v in zip(KEYS,state)},history=H,record=rec,scope=scope,micro=micro,F=st['sourceFlux'],preTD=st['sourcePreTd'],preS=st['sourcePreS'],flux=st['stage']['flux'],poreHeat=st['totals'][0],radLayer=st['stage']['rad_layer'],radSens=st['stage']['rad_sensible'],radASR=st['stage']['rad_ASR'],radOLR=st['stage']['rad_OLR'],radGround=st['stage']['rad_surface'],groundFall=st['groundFall'],groundEvap=st['groundEvap'],groundDep=st['groundDep']))
  hist.append(H)
  if len(rows)>=180:flush()
  if (j+1)%50==0:print(label,j+1,t/SOL,'Tsurface',H[6],'Tmaxdry',state[2].max(),'source',float(source),flush=True)
 flush()
 H=np.asarray(hist);meta=dict(label=label,scope='matched same initial source time zero, no new energy',index=index,depthCenterM=src['depthCenter'],epoch=start,requestedSeconds=float(records[:,0].sum()),acceptedSeconds=t,nSteps=len(hist),failure=failure,source={k:(v.tolist()if isinstance(v,np.ndarray)else v) for k,v in src.items()},referenceArchives=hashes,files=files,initialSourceJ=initial*A,finalSourceJ=float((state[-1]-src['Tref'])@src['cap'])*A,netDeliveryJ=float(source)*A,netTOAJm2=float(toa),maxSurfaceK=float(H[:,6].max()) if len(H)else None,maxPoreK=float(H[:,9].max())if len(H)else None,maxSurfaceLiquidKgM2=float(H[:,8].max())if len(H)else None,maxPoreLiquidKgM2=float(H[:,12].max())if len(H)else None,finalSurfaceK=float(H[-1,6])if len(H)else None)
 (P/f'{label}.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n');print(label,'done',len(hist),failure,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('label',choices=['shallow','middle']);a=ap.parse_args();run(a.label,{'shallow':0,'middle':2}[a.label])
