import json,hashlib,math,random
from pathlib import Path
import numpy as np
import model as m
q=m.q;P=m.P;rng=random.Random(100);checks=0;worst={}
def ck(x,k):
 global checks
 assert x,k;checks+=1
def eq(k,a,b,tol):
 d=abs(a-b);worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,a,b,tol))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Independent parent/child phase and energy remap over variable bed, non-square cells.
for factor in(2,3,4):
 ny=2*factor;nx=4*factor;dx=rng.uniform(.1,.5);dy=rng.uniform(.1,.5);z=np.array([[rng.random()for _ in range(nx)]for _ in range(ny)]);old=m.Mesh.initial(z,dx,dy,factor,2*factor);marks=[i for i in np.flatnonzero(old.left)if rng.random()<.8];new=old.refine(marks);A=old.area;N=len(A)
 T=np.array([rng.choice([260.,m.TM,282.])for _ in range(N)]);L=A*np.where(T>=m.TM,.2,0.);I=A*np.where(T<=m.TM,.1,0.);Vg=A*.8;Md=Vg*15000./(q.RD*T);V=np.array([q.satmass(t,v)for t,v in zip(T,Vg)]);W=L+I+V;C=A*1000.;h=np.where(L>0,np.interp(T,q.q51.TLIQ,q.q51.HLIQ),0.);E=I*np.interp(T,q.q51.TICE,q.q51.HICE)+L*np.interp(T,q.q51.TLIQ,q.q51.HLIQ)+(C+Md*q.CVD)*(T-m.TM)+V*q.uv(T)+.5*m.G*L*L/(m.RHO*A)
 ext=dict(W=W,E=E,C=C,L=L,I=I,V=V,Vg=Vg,Md=Md);ints=dict(T=T,h=h);out,ins,err,parent=m.remap(old,new,ext,ints)
 for k,v in err.items():eq('remap '+k,v,0.,1e-8)
 for k,v in out.items():eq('global '+k,float(v.sum()),float(ext[k].sum()),1e-8)
 for j,(x0,x1,y0,y1) in enumerate(new.rect):
  p=int(old.mapping[y0,x0]);ck(np.all(old.mapping[y0:y1,x0:x1]==p)and p==parent[j],'child actual parent');eq('depth',out['L'][j]/new.area[j],L[p]/A[p],1e-12);eq('temperature',ins['T'][j],T[p],0.)
  phase=q.phase(out['W'][j],out['E'][j],out['C'][j],new.area[j],out['Vg'][j],out['Md'][j],out['V'][j],True,m.G);eq('remap actual T',phase[0],T[p],1e-8)
  for idx,k in ((1,'V'),(2,'I'),(3,'L')):eq('remap actual phase',phase[idx],out[k][j],1e-9)
 # independent polygon overlap and interface length even for partial odd tiles.
 edges={}
 for i,(x0,x1,y0,y1) in enumerate(new.rect):
  for j,(u0,u1,v0,v1) in enumerate(new.rect):
   if x1==u0 and min(y1,v1)>max(y0,v0):edges[i,j,1]=((x1-x0+u1-u0)*dx/2,(min(y1,v1)-max(y0,v0))*dy)
   if y1==v0 and min(x1,u1)>max(x0,u0):edges[i,j,0]=((y1-y0+v1-v0)*dy/2,(min(x1,u1)-max(x0,u0))*dx)
 ck(set(edges)=={(a,b,axis)for a,b,axis,d,w in new.edges},'actual overlap')
 for a,b,axis,d,w in new.edges:eq('width',w,edges[a,b,axis][1],1e-12);eq('distance',d,edges[a,b,axis][0],1e-12)
# Actual fixed run with identical Q94 cadence, compare exact prior solver fields.
z=np.array([[0.,0.,.1,.2],[0.,0.,.1,.2]]);old=m.Mesh.initial(z,.22,.33,2,2);ij=(0,2);src=m.b.Ice(int(old.mapping[ij]),1.6,.1,.4,100.,270.,.01);T=np.where(old.left,260.,280.);C=old.area*np.where(old.left,5000.,1000.);Vg=old.area*8.;RH=np.where(old.left,.6,.1);powers=[m.b.Power(0.,2.,2e5)]
for air in(False,True):
 vol=Vg if air else np.zeros_like(Vg);rh=RH if air else np.zeros_like(RH)
 r=m.simulate(old,src,ij,powers,4e5,2.,.5,.071,T,C,0.,0.,volume=vol,RH=rh,adapt_dt=.5,retain_raw=False)
 ref=m.q94.simulate(m.q94.Mesh(z,.22,.33,2,2),src,powers,4e5,2.,.5,.071,T,C,0.,0.,volume=vol,RH=rh)
 for k in ('W','L','I','V','E','T'):eq('actual Q94 fixed '+k,float(np.abs(r['fields'][k]-ref['fields'][k]).sum()),0.,1e-8)
 # independent adaptive run with nonaligned checkpoint, correct crossing and remap.
 run=m.simulate(old,src,ij,powers,4e5,2.,.5,.071,T,C,0.,0.,volume=vol,RH=rh,adaptive=True,adapt_dt=.37,threshold=.001)
 ck(len(run['regrids'])>0,'actual adaptive heldout');ck(run['rows'][-1]['cross_water_signed']>0,'actual cross')
 for k,v in run['max_error'].items():eq('heldout '+k,v,0.,1e-6 if 'energy'in k or 'thermal'in k or 'mechanical'in k else 1e-8)
# Archived raw regrid snapshots and exact final phase fields.
D=json.load(open('results.json'));ck(sha(Path('reference.npz'))==D['checkpoint_sha'],'final SHA');ck(sha(Path('remap-reference.npz'))==D['remap_checkpoint_sha'],'remap SHA')
for f,h in D['inputs'].items():ck(sha(P/f)==h,'dependency')
with np.load('reference.npz')as a,np.load('remap-reference.npz')as r:
 for name,c in D['cases'].items():
  f={k:a[name+'_'+k]for k in c['field_sha']};A=np.array(c['final_area']);z=np.array(c['final_bed']);left=np.array(c['final_left']);end=c['rows'][-1];s=end['source'];src=c['source']
  for k,h in c['field_sha'].items():ck(hashlib.sha256(f[k].astype('<f8').tobytes()).hexdigest()==h,'field SHA')
  eq('final W phase',float(np.max(abs(f['W']-f['I']-f['L']-f['V']))),0.,1e-10)
  for i,t in enumerate(f['T']):
   H=lambda k:float(q.q51.th.phase_enthalpy(t,k,q.PAR));raw=(f['I'][i]*H('ice')if f['I'][i]else 0)+(f['L'][i]*H('liquid')if f['L'][i]else 0)+(f['C'][i]+f['Md'][i]*(q.PAR.cp-q.PAR.R))*(t-m.TM)+f['V'][i]*(H('vapour')-q.RV*t)+.5*m.G*f['L'][i]**2/(m.RHO*A[i]);eq('archive raw cell E',raw,f['E'][i],.01)
  final=float(f['E'].sum())+s['thermal_J']+s['hydro_J']+m.G*(src['bed_m']*s['water_kg']+float(np.dot(z,f['W'])))+end['Dsrc']+end['Dface']+end['bank'];eq('final total E',final,c['initial']['E'],1e-6);eq('final total W',float(f['W'].sum())+s['water_kg'],c['initial']['W'],1e-10);eq('final boundary W',float(f['W'][left].sum())-c['initial']['leftW'],end['cross_water_signed'],1e-10);eq('final boundary E',float(f['E'][left].sum())-c['initial']['leftE'],end['cross_thermal_signed']+end['cross_hydro_signed']+end['inside_left_hydro'],1e-6)
  for row in c['rows']:eq('bank',row['bank']+row['delivered'],c['bank'],1e-8);eq('native work',row['Dface'],row['Dnative'],1e-8)
  for j,e in enumerate(c['regrids']):
   pre=f'{name}_{j}_';pa=r[pre+'parent'];oldA=r[pre+'old_area'];newA=r[pre+'new_area'];oldz=r[pre+'old_z'];newz=r[pre+'new_z'];ck(np.array_equal(pa,e['parent']),'parent SHA content');ck(len(oldA)==e['old_cells']and len(newA)==e['new_cells'] and len(newA)>len(oldA),'monotone refined cells');frac=newA/oldA[pa]
   for k in ('W','L','I','V','E','C','Vg','Md'):
    oldv=r[pre+'old_'+k];newv=r[pre+'new_'+k];eq('raw child partition '+k,float(np.max(abs(newv-oldv[pa]*frac))),0.,1e-12);eq('raw parent conservation '+k,float(np.max(abs(np.bincount(pa,weights=newv,minlength=len(oldA))-oldv))),0.,1e-7)
   for k in ('T','h'):ck(np.array_equal(r[pre+'new_'+k],r[pre+'old_'+k][pa]),'intensives unchanged')
   oldH=.5*m.G*r[pre+'old_L']**2/(m.RHO*oldA);newH=.5*m.G*r[pre+'new_L']**2/(m.RHO*newA);eq('raw hydro parent',float(np.max(abs(np.bincount(pa,weights=newH,minlength=len(oldA))-oldH))),0.,1e-10);oldPE=m.G*oldz*r[pre+'old_W'];newPE=m.G*newz*r[pre+'new_W'];eq('raw bed PE parent',float(np.max(abs(np.bincount(pa,weights=newPE,minlength=len(oldA))-oldPE))),0.,1e-10);ck(pa[e['source_new']]==e['source_old'],'source cell exact retained')
  if c['cut']:ck(not c['regrids'] and end['cross_water_signed']==end['cross_thermal_signed']==0.,'no front across cut')
  for k,v in c['max_error'].items():eq(k,v,0.,1e-8 if 'water'in k else 1e-6)
  if 'expanded_fine_L1'in c:
   fine=name.rsplit('_',1)[0]+'_fine'if name.endswith(('_coarse','_adaptive')) else name.split('_')[0]+'_base_fine'if name.endswith('_threshold')else name+'_fine';mapping=a[name+'_mapping'];fm=a[fine+'_mapping'];count=np.bincount(mapping.ravel());cnt=np.bincount(fm.ravel())
   for k in('W','L','I','V','E'):eq('map score '+k,float(np.abs((f[k]/count)[mapping]-(a[fine+'_'+k]/cnt)[fm]).sum()),c['expanded_fine_L1'][k],1e-9)
for mode in('thermal','air'):
 for tag in('base','finegrid'):
  pre=mode+'_'+tag;ck(D['cases'][pre+'_adaptive']['phase_map_L1']<D['cases'][pre+'_coarse']['phase_map_L1'],'adaptive phase improves')
B=json.load(open('benchmark.json'));ck(B['model_sha']==sha(Path('model.py')) and B['results_sha']==sha(Path('results.json')),'benchmark exact model and archive')
for k,v in B['measured'].items():
 for mode,r in v.items():
  ck(len(r['CPU_s'])==3 and len(r['wall_s'])==3 and min(r['CPU_s'])>0,'repeat CPU')
  ck(r['face_visits']==D['cases'][k+'_'+mode]['face_visits'] and r['phase_calls']==D['cases'][k+'_'+mode]['phase_calls'],'benchmark actual work')
  eq('benchmark median',r['CPU_median'],float(np.median(r['CPU_s'])),1e-12);eq('benchmark CPU ratio',r['CPU_ratio'],r['CPU_median']/v['fine']['CPU_median'],1e-12)
Path('verification.json').write_text(json.dumps(dict(checks=checks,worst=worst),indent=2,sort_keys=True)+'\n');print(checks,worst)
