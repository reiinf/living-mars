"""Actual Q117 feedback after contact; no rate selected for convection.
Independent disjoint actual Q105 rows and archived initial states.
"""
from model import *
import time

def controls(r):
 _,tau,rad,dt,cloud,couple,both=next(c for c in q.CONFIGS if c[0]==r['config'])
 return dict(tau=tau,r=rad,cloud=cloud,couple=couple,both=both)

def advance(A,U,M,C,controls,dt,seconds,apply):
 start=q.vec(A,U,M);state=[start];pre=[];post=[];logs=[];summary=[];status='pass';reason=None
 if apply:
  A,st=adjust(A,U,M,C);logs.append(st);status=st['status'];reason=st['mode'] if status!='pass' else None
  state=[q.vec(A,U,M)]
 for at in np.arange(0.,seconds,dt):
  if status!='pass':break
  try:
   h=min(dt,seconds-at);N,u,f,d=q.step(A,U,M,C,h,**controls);pre.append(q.vec(N,u,f));summary.append([d[k]for k in ('upperDm','lowerDm','upperFall','groundSnow','dS','contrast')])
   if apply:
    B,st=adjust(N,u,f,C);logs.append(st)
    if st['status']!='pass':status='fail closed';reason=st['mode'];break
   else:B=N
   post.append(q.vec(B,u,f));A,U,M=B,u,f
   state.append(q.vec(A,U,M))
  except (ValueError,FloatingPointError) as e:status='fail closed';reason=str(e);break
 ledger=q.books(A,U,M)-q.books(*unpack(start));S=q.entropy(A,U,M,C)-q.entropy(*unpack(start),C)
 out=dict(status=status,reason=reason,elapsedSeconds=min(seconds,(len(state)-1)*dt),steps=len(state)-1,dt=dt,initialContrast=contrast(unpack(start)[0]),finalContrast=contrast(A),postMax=max(contrast(unpack(x)[0])for x in state),beforeContactMax=max([contrast(unpack(x)[0])for x in pre]or[contrast(A)]),contacts=int(sum(x['mode']not in ('unchanged','packet rejected','dry rejected') for x in logs)),packets=float(sum(x['packetKgM2']for x in logs)),heat=float(sum(x['heatJm2']for x in logs)),contactEntropy=float(sum(x['dS']for x in logs)),dS=S,ledger=ledger.tolist(),endIce=A[:,2].tolist(),groundFrost=M,transfers=np.sum(summary,axis=0).tolist()if summary else [0.]*6,contactModes=[x['mode']for x in logs],contactStatuses=[x['status']for x in logs])
 raw=dict(input=start,state=np.array(state),pre=np.array(pre).reshape(-1,10),post=np.array(post).reshape(-1,10),q117=np.array(summary).reshape(-1,6))
 return out,raw

def main():
 t=time.process_time();rng=np.random.default_rng(20261231123);rows=[];raw={}
 # Every inverted archived endpoint, plus 12 stable disjoint controls.
 source=list(initial_cases());inverted=[v for v in source if contrast(unpack(v[2])[0])>TOL];stable=[v for v in source if contrast(unpack(v[2])[0])<=TOL]
 selected=inverted+[stable[k]for k in rng.choice(len(stable),12,replace=False)]
 def one(key,A,U,M,C,c,dt,seconds,meta):
  x,xx=advance(A,U,M,C,c,dt,seconds,True);y,yy=advance(A,U,M,C,c,dt,seconds,False)
  for tag,z in [('adj',xx),('raw',yy)]:
   for k,v in z.items():raw[f'{key}_{tag}_{k}']=v
  rows.append(dict(key=key,C=C,controls=c,**meta,adjusted=x,unadjusted=y))
 for id,r,a in selected:
  A,U,M=unpack(a);one('end'+str(id),A,U,M,r['Csoil'],controls(r),120,600,dict(group='archive endpoint',case=r['case'],config=r['config'],id=id))
 # 24 independent actual Q105 states omitted from Q117 lat/season design.
 # Deliberately stratified by mean-pressure source support; all initial zero cloud.
 sel,base,lower=q.select();used={(j,i)for _,_,j,i in sel};cats=[('mean',base>1),('base',(base>0)&(base<=1)),('dry',(base<=0)&(lower<=0))]
 for label,mask in cats:
  opts=[(int(j),int(i))for j,i in np.argwhere(mask)if (int(j),int(i)) not in used]
  for at in rng.choice(len(opts),8,replace=False):
   j,i=opts[at];A,U,M,C=q.actual(j,i);used.add((j,i));name='new'+str(j)+'_'+str(i)
   # Same actual Q117 phase/drag controls, no forced heat or seeded cloud.
   c=dict(tau=600.,r=32e-6,cloud=True,couple=True,both=True)
   one(name,A,U,M,C,c,120,1200,dict(group='disjoint actual Q105',category=label,j=j,i=i,Ls=float(q.q.END[j]),lat=int(q.q.lat[i])))
 # Pack by category so archive under 800k, actual state+per-step raw data.
 for idx,tag in enumerate(('end','new')):
  p=P/f'feedback-{tag}.npz';np.savez_compressed(p,**{k:v for k,v in raw.items()if k.startswith(tag)});assert p.stat().st_size<800000
  print(tag,p.stat().st_size)
 result=dict(rows=rows,CPU=time.process_time()-t)
 (P/'feedback.json').write_text(json.dumps(result,indent=2,allow_nan=False))
 for group in ('archive endpoint','disjoint actual Q105'):
  rr=[x for x in rows if x['group']==group];print(group,len(rr),sum(x['adjusted']['status']=='pass' for x in rr),sum(x['unadjusted']['status']=='pass' for x in rr),'adjusted reinversion',max(x['adjusted']['beforeContactMax'] for x in rr),'post',max(x['adjusted']['postMax']for x in rr),'unadjusted max',max(x['unadjusted']['postMax']for x in rr),'contacts',sum(x['adjusted']['contacts']for x in rr))
  for x in rr:
   if x['adjusted']['status']!='pass':print('FAIL',x['key'],x['adjusted']['reason'],x['adjusted']['elapsedSeconds'],x['adjusted']['beforeContactMax'])
if __name__=='__main__':main()
