"""Q192 actual Q186 event phase with conservative 200/100s transport subcycles."""
from pathlib import Path
import sys,math,threading,hashlib,time,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-168'));import cohorts as K
sys.path.insert(0,str(D/'Q-178'));import accelerator as Acc
tab=Acc.old
import importlib.util
sp=importlib.util.spec_from_file_location('q180_q179',D/'Q-179/model.py');D179=importlib.util.module_from_spec(sp);sys.modules[sp.name]=D179;sp.loader.exec_module(D179)
D155=K.X.D155.drag
class Policy:
 def __init__(self):self.p=Acc.Policy()
 def lookup(self,T,r,area,remaining,mode):
  M,kind,cost=self.p.lookup(T,r,area,remaining,mode)
  if r>100 and kind=='empirical':return None,'large-exact',0.,None
  return M,kind,cost,None
assert K.O is tab.X.O
X=tab.X;O=K.O;BASE=K.optical_column;G=K.multicol.__globals__;OLD=G['properties']
KEYS=('q','s','I','N','U','Ng')
def digest(a):return hashlib.sha256(np.asarray(a,dtype='<f8').tobytes()).hexdigest()
class Provider:
 def __init__(self,mode,table,records):
  if mode not in ('exact','finite','hybrid','legacy'):raise ValueError('explicit optical mode')
  self.mode=mode;self.table=table;self.records=records;self.loc=threading.local();self.lock=threading.Lock()
 def __enter__(self):
  assert K.optical_column is BASE and G['properties']is OLD;X.reset();O.lib();O.q125();X.fixed(1);K.L.lib();K.optical_column=self.column;G['properties']=self.prop;return self
 def __exit__(self,*_):
  K.optical_column=BASE;G['properties']=OLD
 def column(self,Ts,T,q,I,N,S,mu,alb):
  items=[]
  for j in range(2):
   for k in np.flatnonzero(I[j]>0):
    r=float(K.radius(I[j,k],N[j,k])*1e6);aa=N[j,k]*math.pi*(r*1e-6)**2;items.append((float(T[j]),r,float(aa),j,int(k)))
  self.loc.items=items;self.loc.pos=0;self.loc.remaining=tab.BUDGET;self.loc.rows=[]
  key=hashlib.sha256(np.asarray(q,dtype='<f8').tobytes()+np.asarray(I,dtype='<f8').tobytes()+np.asarray(N,dtype='<f8').tobytes()).hexdigest()
  y=BASE(Ts,T,q,I,N,S,mu,alb);assert self.loc.pos==len(items)
  with self.lock:
   assert key not in self.records;self.records[key]=dict(items=self.loc.rows,remaining=self.loc.remaining,flux=np.array(y[0]),tau=np.array(y[1]['sw'][:,0]))
  return y
 def prop(self,T,r,source):
  i=self.loc.pos;tt,rr,area,j,k=self.loc.items[i];assert (T,r)==(tt,rr);self.loc.pos=i+1
  if self.mode in ('exact','legacy'):M=None;kind='exact';cost=0.;cell=None
  else:M,kind,cost,cell=self.table.lookup(T,r,area,self.loc.remaining,self.mode)
  if M is None:
   if r<=100:sw,b,tail=(O.properties(T,r,source) if self.mode=='legacy' else X.batch_original(T,r,source))
   else:sw,b,tail=K.L.properties(T,r,source)
   M=np.vstack((sw,b,tail));kind='exact-'+kind if kind!='exact'else'exact'
  else:sw,b,tail=M[0],M[1:-1],M[-1];self.loc.remaining-=cost
  self.loc.rows.append((T,r,area,j,k,kind,cost,M.copy(),None if cell is None else cell['bounds']))
  return sw,b,tail
def run(args,z,m,rec,reverse,mode,table):
 records={};start=time.monotonic();cpu=time.process_time()
 sys.path.insert(0,str(D/'Q-186'));import phase_event as PE
 phaseOld=K.phase;phaseMeta={}
 def phase(q,I,N,U,z,dt,alpha,wgt,reverse=False):
  a=PE.phase(q,I,N,U,z,dt,alpha,wgt,reverse,subdt=50.,method='event');phaseMeta.update(a[-1]);return a[:-1]
 dragInfo=dict(calls=0,legacy=0,extended=0,maxForceRelative=0.,maxRe=0.,maxMa=0.,maxKnD=0.,extensionRows=[])
 def drag(T,P,r):
  d=D179.drag(T,P,r);extended=d.get('domain')=='Q179 continuum extension';dragInfo['calls']+=1;dragInfo['extended']+=int(extended);dragInfo['legacy']+=int(not extended);dragInfo['maxForceRelative']=max(dragInfo['maxForceRelative'],abs(d['forceRelative']));dragInfo['maxRe']=max(dragInfo['maxRe'],d['Re']);dragInfo['maxMa']=max(dragInfo['maxMa'],d['Mach']);dragInfo['maxKnD']=max(dragInfo['maxKnD'],d['KnD'])
  if extended:dragInfo['extensionRows'].append([T,P,r,d['v'],d['Re'],d['Mach'],d['KnD'],d['forceRelative']])
  else:
   # Exact original branch parity is checked by Q179's original call;
   # independent sampling in verifier calls Q155 separately.
   assert d['Re']<=10 and d['Mach']<=.01
  return d
 assert K.X.D155.drag is D155
 try:
  K.X.D155.drag=drag
  if mode in ('coarse','refined'):K.phase=phase
  else:raise ValueError('actual transport refinement mode')
  with Provider('hybrid',table,records):out=K.run_step(*args,z,m,rec,K.C.OMEGA,var=.1,bins=3,alpha=1.,broad=True,reverse=reverse)
 finally:K.X.D155.drag=D155;K.phase=phaseOld
 out[6].update(phaseMeta)
 return out,records,dict(wall=time.monotonic()-start,cpu=time.process_time()-cpu,drag=dragInfo)
def compact_records(records):
 # Per-column order deterministic by hash; every positive query gets metadata
 # and a hash of exact applied 37x3 moments, plus actual weighted depth and flux.
 keys=sorted(records);rows=[];flux=[];tau=[];hashes=[];large=[];kinds={};bud=[]
 for i,key in enumerate(keys):
  r=records[key];flux.append(r['flux']);tau.append(r['tau']);bud.append(tab.BUDGET-r['remaining'])
  for T,rr,area,j,k,kind,cost,M,cell in r['items']:
   kinds[kind]=kinds.get(kind,0)+1;rows.append((i,T,rr,area,j,k,kind,cost));hashes.append(digest(M)); 
   if rr>100:large.append((i,T,rr,area,j,k,kind,cost,float(area*M[0,0])))
 codes=sorted(kinds);coords=np.array([(*r[:6],codes.index(r[6]),r[7])for r in rows],float).reshape(-1,8)
 return dict(coords=coords,flux=np.asarray(flux).reshape(-1,8),tau=np.asarray(tau).reshape(-1,2),budget=np.asarray(bud),colhash=np.array(keys,dtype='S64'),momenthash=np.array(hashes,dtype='S64')),dict(codes=codes,kinds=kinds,columns=len(keys),positiveCohorts=len(rows),maxBudget=max(bud,default=0.),large=large)
def reference_audit(records,table,mode):
 rows=[];hashes=[];flux=[];coords=[];keys=sorted(records);codes=[]
 for i,key in enumerate(keys):
  remain=tab.BUDGET;rr=records[key]
  for T,r,area,j,k,kind0,c0,M0,cell0 in rr['items']:
   M,kind,cost,cell=table.lookup(T,r,area,remain,mode)
   if M is None:M=M0;kind='exact-'+kind;cost=0.
   else:remain-=cost
   err=float(np.max(abs(M-M0))*area);assert err<=cost+1e-18,(T,r,area,kind,cost,err)
   rows.append((i,T,r,area,j,k,kind,cost,err));hashes.append(digest(M)); 
  assert remain>=0.
 codes=sorted(set(x[6]for x in rows));ar=np.asarray([(*x[:6],codes.index(x[6]),x[7],x[8])for x in rows],float)
 return dict(coords=ar,momenthash=np.array(hashes,dtype='S64'),colhash=np.array(keys,dtype='S64')),dict(codes=codes,maxWeightedError=float(ar[:,8].max()),maxIndividualBudget=float(ar[:,7].max()),violations=0,queries=len(rows))
