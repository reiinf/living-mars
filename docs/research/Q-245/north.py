"""Finite last-north-band stock and monthly/seasonal forcing diagnostic.
Exact uncached suboperator replay at exhaustion or minimum selected endpoint.
No local annual/perennial or real geographic extent claim.
"""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));import cached as c
q=c.q129
def run():
 j=json.loads((P/'continue-index.json').read_text());band=int(np.flatnonzero(q.lat==85)[0]);minimum=None;ever=[];rows=[];raw={};last=None;checks=0
 for ch in j['chunks']:
  with np.load(P/ch['file'],allow_pickle=False) as a:
   f=ch.get('entryPrefix','');states=a[f+'states'];rec=a[f+'records'];stats=a[f+'stats']
  if last is not None:assert np.array_equal(states[0],last);checks+=1
  last=states[-1].copy();gg=states[:,band,9];assert np.all(gg>=0);checks+=len(gg)
  nmask=q.lat>0;assert np.all(states[:,nmask,9]@q.W[nmask]>=0);checks+=len(gg)
  def pair(i):return states[i].copy(),states[i+1].copy(),rec[i].copy(),stats[i].copy()
  for i in np.flatnonzero((gg[:-1]>0)!=(gg[1:]>0)):
   pre,post,r,s=pair(int(i));name='transition'+str(len(ever));raw[name+'_before']=pre;raw[name+'_after']=post;raw[name+'_record']=r
   ever.append(dict(key=name,sol=ch['sol'],localStep=int(i),step=int(r[4])+1,t=float(r[0]+r[1]),Ls=float(q.END[int(r[2])]),kgm2Before=float(gg[i]),kgm2After=float(gg[i+1]),positiveAfter=bool(gg[i+1]>0)))
  i=int(np.argmin(gg[1:]))
  if minimum is None or gg[i+1]<minimum[0]:minimum=(float(gg[i+1]),ch['sol'],i,*pair(i))
  rows.append(dict(sol=ch['sol'],minKgM2=float(gg.min()),maxKgM2=float(gg.max()),endKgM2=float(gg[-1]),northKg=float(states[-1,nmask,9]@q.W[nmask]*q.AREA),northZeroEndpoints=int(np.count_nonzero(states[1:,nmask,9].sum(1)==0)),n85ZeroEndpoints=int(np.count_nonzero(gg[1:]==0)),newPositiveAfterZero=int(np.count_nonzero((gg[:-1]==0)&(gg[1:]>0)))))
 # raw replay of first exhaustion, if present; otherwise minimum.
 zz=next((x for x in ever if not x['positiveAfter']),None)
 if zz:
  ch=j['chunks'][zz['sol']-1];i=zz['localStep']
  with np.load(P/ch['file'],allow_pickle=False) as a:
   f=ch.get('entryPrefix','');pre=a[f+'states'][i].copy();post=a[f+'states'][i+1].copy();r=a[f+'records'][i].copy();s=a[f+'stats'][i].copy()
  which='first accepted N85 exhaustion';sol=ch['sol']
 else:
  _,sol,i,pre,post,r,s=minimum;which='smallest accepted N85 endpoint'
 ext=c.e;SCALARS=j['keys'][:-3]
 a,u,m=q.unpack(pre);b,z,mm,st,stage,keys,calls,fix,phase,extra=ext.step(a,u,m,float(r[1]),q.SOL[int(r[2])],strict=True,conditional=True,extend=True)
 assert np.array_equal(q.pack(b,z,mm),post);assert np.array_equal(np.array([st[k]for k in SCALARS]+st['contacts']),s);checks+=2
 # Exact half-stage decomposition. Ground M changes only during these stages;
 # radiation changes terrain U, but not M. Closed stocks can disappear without
 # implying actual ice geography or permanent disappearance beyond this window.
 seq=[];prior=pre[band,9]
 for k,stage0 in zip(keys,stage):
  val=float(stage0[band,9]);seq.append(dict(stage=k,groundKgM2=val,deltaFromPreviousStageKgM2=val-prior));prior=val
 assert seq[-1]['groundKgM2']==post[band,9];checks+=1
 raw.update(selected_before=pre,selected_after=post,selected_record=r,selected_stats=s,selected_stage=stage)
 np.savez_compressed(P/'north-replay.npz',**raw)
 assert (P/'north-replay.npz').stat().st_size<800000
 out=dict(note='accepted endpoints only, last positive band may exhaust numerically or return; no perimeter, permanent ice label or actual geographic inference. Raw conditional replay, no extra forcing.',checks=checks,transitions=ever,sols=rows,selected=dict(reason=which,sol=sol,localStep=i,globalStep=int(r[4])+1,Ls=float(q.END[int(r[2])]),t=float(r[0]+r[1]),beforeKgM2=float(pre[band,9]),afterKgM2=float(post[band,9]),stageGroundStock=seq))
 (P/'north.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out['checks'],out['selected'],out['transitions'])
if __name__=='__main__':run()
