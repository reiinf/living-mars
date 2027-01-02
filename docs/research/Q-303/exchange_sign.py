"""Chronological new route-sign events relative to Q296 only, not the entire
season. Physical stage replay, exact local settling and signed direct exchange
amounts, no imposed onset or threshold."""
from audit import P,q,ext,SCALARS
from retention import read,sha
import numpy as np,json
def run():
 prior=P.parent/'Q-296';old=json.loads((prior/'continue-index.json').read_text())
 cur=json.loads((P/'continue-index.json').read_text())
 def signs(rt):
  return np.stack((rt[:,:,:,1]>0,rt[:,:,:,2]<0,rt[:,:,:,2]>0),axis=-1)
 oldCount=np.zeros((q.N,3),int);lastPrior={}
 for c in old['chunks']:
  s,r,rt=read(prior,c);mask=signs(rt);oldCount+=mask.sum((0,1))
  for b,k in np.argwhere(mask.any((0,1))):
   b,k=int(b),int(k);i,h=map(int,np.argwhere(mask[:,:,b,k])[-1]);lastPrior[b,k]=dict(sol=c['sol'],localStep=i,half=h,globalStartingStep=int(r[i,4]),activeLs=float(q.END[int(r[i,2])]),amount=float(rt[i,h,b,1 if k==0 else 2]))
 newCount=np.zeros_like(oldCount);events={};data={};raw={};counts=0
 for c in cur['chunks']:
  s,r,rt=read(P,c)
  with np.load(P/c['file'],allow_pickle=False) as a:stats=a[c.get('entryPrefix','')+'stats']
  data[c['sol']]=(s,r,rt,stats)
  m=signs(rt);newCount+=m.sum((0,1));counts+=m.size
  for i,h,b,k in np.argwhere(m):
   b,k=int(b),int(k);key=(b,k)
   if oldCount[b,k]!=0 or key in events:continue
   events[key]=dict(sol=c['sol'],localStep=int(i),half=int(h),band=b,latitude=float(q.lat[b]),kind=['snow','directSublimation','directDeposition'][k],globalStartingStep=int(r[i,4]),h=float(r[i,1]),activeLs=float(q.END[int(r[i,2])]),amount=float(rt[i,h,b,1 if k==0 else 2]))
 replay={}
 for e in events.values():
  sol,i=e['sol'],e['localStep'];key=(sol,i);s,r,rt,stats=data[sol]
  if key not in replay:
   # Independently observe actual signed return amounts of raw operators
   # (not the trajectory capture helper and no endpoint inference).
   rawRoute=np.zeros((2,q.N,3));sc=[0];fc=[0];oldSettle=q.q.settle;oldSurface=q.q.surface
   def seenSettle(A,U,M,C,*args,**kw):
    ans=oldSettle(A,U,M,C,*args,**kw);j=sc[0];sc[0]+=1
    half=j//(2*q.N);band=(j%(2*q.N))//2;layer=int(args[0]);rawRoute[half,band,1 if layer==0 else 0]=ans[-1]['fell'];return ans
   def seenSurface(A,U,M,C,*args,**kw):
    ans=oldSurface(A,U,M,C,*args,**kw);j=fc[0];fc[0]+=1
    rawRoute[j//q.N,j%q.N,2]=ans[-1]['dm'];return ans
   try:
    q.q.settle=seenSettle;q.q.surface=seenSurface
    B,V,Z,st,stg,keys,*_=ext.step(*q.unpack(s[i]),float(r[i,1]),q.SOL[int(r[i,2])],strict=True,conditional=True,extend=True)
   finally:q.q.settle=oldSettle;q.q.surface=oldSurface
   assert sc[0]==4*q.N and fc[0]==2*q.N;assert np.array_equal(rawRoute,rt[i]);counts+=2+rawRoute.size
   assert np.array_equal(q.pack(B,V,Z),s[i+1]);assert np.array_equal(np.array([st[k] for k in SCALARS]+st['contacts']),stats[i]);counts+=2
   dd=dict(zip(keys,stg))
   # Actual stage ground budget is snow + direct. The sign itself is
   # captured from exact operator return, independently crosschecked in
   # pathway_audit; check the selected stage here as well.
   d=np.stack((dd['P1'][:,9]-s[i,:,9],dd['P2'][:,9]-dd['P1'][:,9]))
   assert np.max(abs(d-rt[i,:,:,1:].sum(2)))<1e-9;counts+=2*q.N
   sid=f'sol{sol:02}step{i:02}';raw[sid+'_stages']=stg;raw[sid+'_state']=s[i:i+2];raw[sid+'_record']=r[i]
   replay[key]=dict(rawKey=sid,sol=sol,localStep=i,exactEndpointStats=True,exactAllRouteAmounts=True)
  e['rawKey']=replay[key]['rawKey']
 assert len(events)==int(np.sum((oldCount==0)&(newCount>0)));counts+=1
 inactive=[]
 for b,k in np.argwhere((oldCount>0)&(newCount==0)):
  b,k=int(b),int(k);inactive.append(dict(band=b,latitude=float(q.lat[b]),kind=['snow','directSublimation','directDeposition'][k],priorCount=int(oldCount[b,k]),currentCount=0,lastPriorEvent=lastPrior[b,k]))
 if raw:np.savez_compressed(P/'exchange-replay.npz',**raw)
 out=dict(scope="new route signs relative only to Q296's exact accepted interval; all actual half-step path signs, inactiveFormerSigns describes absence during this finite window, not a proof of permanent disappearance; no claim of external empirical onset",priorIndexSha=sha(prior/'continue-index.json'),latitude=q.lat.tolist(),pathOrder=['snow','directSublimation','directDeposition'],checks=counts,priorCounts=oldCount.tolist(),currentCounts=newCount.tolist(),newEvents=list(events.values()),inactiveFormerSigns=inactive,replay=list(replay.values()))
 (P/'exchange-signs.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('new exchange signs',counts,len(events),len(replay))
if __name__=='__main__':run()
