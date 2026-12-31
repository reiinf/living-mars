"""Fresh direct Q144/Q167 actual late query challenge; no claim exact global trajectory."""
import provider as V
import numpy as np,json
P=V.P;K=V.K
def test(mode,j):
 r=json.load(open(P/(mode+'.json')));row=r['steps'][j];f=np.load(P/row['query']['file']);x=f['coords'];codes=row['info']['codes'];policy=V.Policy();chosen=set()
 for kind in sorted(set(codes)-{'exact','exact-large-exact'}):
  k=codes.index(kind);ids=np.flatnonzero(x[:,6]==k)
  if len(ids):chosen.update((int(ids[np.argmax(x[ids,7])]),int(ids[np.argmin(x[ids,1])])) )
 # Largest actual >100 remains direct and evaluated independently.
 ids=np.flatnonzero(x[:,2]>100)
 if len(ids):chosen.add(int(ids[np.argmax(x[ids,3])]))
 out=[]
 for i in sorted(chosen):
  col,T,rr,area,l,k,code,cost=x[i];kind=codes[int(code)];remain=V.tab.BUDGET
  for a in x[(x[:,0]==col)]:
   if np.array_equal(a,x[i]):break
   remain-=a[7]
  M,why,charge,_=policy.lookup(T,rr,area,remain,mode)
  props=K.O.properties(T,rr) if rr<=100 else K.L.properties(T,rr);E=np.vstack(props)
  if kind.startswith('exact'):
   assert V.digest(E)==f['momenthash'][i].decode();M=E;assert cost==0
  else:assert kind==why and cost==charge and V.digest(M)==f['momenthash'][i].decode()
  err=float(area*np.max(abs(E-M)));assert err<=cost+1e-18,(mode,j,T,rr,kind,cost,err)
  out.append(dict(row=i,T=T,r=rr,area=area,kind=kind,cost=cost,weightedError=err,maxMomentError=float(np.max(abs(E-M))),hashExact=V.digest(E)))
  print(mode,j,kind,T,rr,err,cost,flush=True)
 return dict(mode=mode,index=j,time=row['time'],checks=len(out),maxWeighted=max(x['weightedError']for x in out),rows=out)
if __name__=='__main__':
 r=json.load(open(P/'hybrid.json'));assert r['status']=='complete'
 out=[test('hybrid',len(r['steps'])-1),test('finite',0)]
 (P/'heldouts.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
