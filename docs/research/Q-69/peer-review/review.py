"""Small independent Q69 finite source and dynamic-pruning audit."""
from pathlib import Path
import math,sys,hashlib,json
import numpy as np
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
q=m.q48;n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=abs(x-y);worst[k]=max(worst.get(k,0.),err);check(err<=t,(k,x,y,t))
rng=np.random.default_rng(6928)
for i in range(250):
 A=10**float(rng.uniform(-1,5));B=10**float(rng.uniform(-1,5));bed=float(rng.uniform(-10,10));old=float(rng.uniform(0,20))*A;recv=float(rng.uniform(0,20))*B;request=float(rng.uniform(0,20))*A
 g=q.Grid(np.array([[0.]]),np.array([[B]]),1.,1.);v=np.array([recv]);D=m.Donor(0,bed,A,old)
 # Independent analytic linear head condition and source bed sill.
 H=bed+old/A;hr=recv/B;cap=min(request,old,max(0.,A*(H-max(0.,bed))),max(0.,(H-hr)/(1/A+1/B)))
 s,r=m.inject(g,v,D,old,request)
 eq(r['debit_m3'],cap,1e-10*max(1.,cap),'source cap')
 eq(s+v[0],old+recv,1e-10*max(1.,old+recv),'source stock')
 direct=(bed*old+.5*old*old/A)+.5*recv*recv/B-(bed*s+.5*s*s/A)-.5*v[0]*v[0]/B
 eq(r['source_diss_m4'],direct,1e-9*max(1.,abs(bed*old+.5*old*old/A)+.5*recv*recv/B),'PE primitive')
 check(s>=0 and v[0]>=0 and r['source_diss_m4']>=-1e-8,'finite positive')
# Same-time pulses ordered, exact non-divisible boundaries, late zero pulse, initially dry upper bed.
g=q.Grid.rectangular(np.array([[0.,2.,3.,1.,0.]]),10.,10.);v=np.zeros(g.shape)
don=[m.Donor(2,5.,100.,20.),m.Donor(2,6.,100.,9.)]
events=[m.Pulse(0.,0,5.),m.Pulse(.17,0,9.),m.Pulse(.17,1,7.),m.Pulse(1.13,0,50.),m.Pulse(2.19,1,0.)]
R=m.Routing(g,v,don)
a=R.run(events,duration_s=2.19,dt_s=.41,record=3,mode='dynamic');b=R.run(events,duration_s=2.19,dt_s=.41,record=3,mode='full');s=R.run(events,duration_s=2.19,dt_s=.41,record=3,mode='static-negative-control')
check(np.array_equal(a['final'],b['final']) and a['events']==b['events'] and a['donor_final']==b['donor_final'],'dynamic exact')
check(not np.array_equal(a['final'],s['final']),'stale static invalid')
check([x['time_s'] for x in a['events']]==[x.time_s for x in events],'exact event boundaries')
check([x['donor'] for x in a['events']]==[x.donor for x in events],'same-time input order')
check(a['rows'][-1]['time_s']==2.19 and a['rebuild_count']>0,'final time/rebuild')
eq(a['max_abs_global_stock_residual_m3'],0,1e-10,'perched stock')
eq(a['max_abs_PE_residual_J'],0,1e-7,'perched energy')
# Repeated random small masked actual geometry, arbitrary schedule, same reference pair.
for i in range(35):
 z=rng.uniform(-1,5,(4,5));valid=rng.random(z.shape)>.2;valid[2,2]=True
 g=q.Grid.rectangular(z,10.,11.,valid);v=np.zeros(g.shape);ids=np.flatnonzero(valid.ravel());v.ravel()[ids[0]]=float(rng.uniform(0,20))
 j=int(rng.choice(ids));d=m.Donor(j,float(g.z[j])+float(rng.uniform(.1,2)),7.,float(rng.uniform(.1,5)));events=[m.Pulse(.15,0,d.volume_m3*.3),m.Pulse(.15,0,d.volume_m3*.2),m.Pulse(1.07,0,d.volume_m3)]
 R=m.Routing(g,v,[d]);a=R.run(events,duration_s=2.,dt_s=.17,record=2,mode='dynamic');b=R.run(events,duration_s=2.,dt_s=.17,record=2,mode='full')
 check(np.array_equal(a['final'],b['final']),'random exact dynamic')
 check(a['events']==b['events'],'random exact events')
 check(a['face_visits']<=b['face_visits'],'pruning visit bound')
 eq(a['max_abs_global_stock_residual_m3'],0,1e-10,'random stock')
 eq(a['max_abs_PE_residual_J'],0,1e-6,'random energy')
# Latest public source/control guards and immutable snapshots.
def reject(f,k):
 try:f();ok=False
 except (ValueError,TypeError):ok=True
 check(ok,k)
g=q.Grid.rectangular(np.array([[0.,2.]]),10.,10.);v=np.array([0.,0.]);d=m.Donor(0,1.,10.,1.)
for vv,old,req in [(np.zeros(1),1.,1.),(np.zeros(2,dtype=np.float32),1.,1.),(np.array([-1.,0.]),1.,1.),(np.array([np.nan,0.]),1.,1.),(v,2.,1.),(v,1.,-1.),(v,float('nan'),1.)]:
 reject(lambda vv=vv,old=old,req=req:m.inject(g,vv,d,old,req),'source input guard')
bad=m.Donor(3,1.,10.,1.);reject(lambda:m.inject(g,v,bad,1.,1.),'source endpoint guard')
ro=v.copy();ro.flags.writeable=False;reject(lambda:m.inject(g,ro,d,1.,1.),'readonly input')
R=m.Routing(g,v,[d]);reject(lambda:R.run(onProgress=1),'callback guard')
v[0]=100.;g.z[0]=500.
r=R.run([m.Pulse(0.,0,1.)],duration_s=.2,dt_s=.1,record=1,onProgress=lambda row:row.update(global_stock_residual_m3=999))
eq(r['final'].sum()+sum(r['donor_final']),1.,1e-12,'caller source copy')
check(all(x['global_stock_residual_m3']!=999 for x in r['rows']),'callback copy')
check(not R._g.z.flags.writeable and all(not arr.flags.writeable for color in R._full for arr in color),'private core readonly')
# Read actual full/dynamic maps independently; hash raw checkpoint and verify total ledger.
data=json.loads((P/'results.json').read_text());actual={}
for site,o in data.items():
 ref=P.parent/'Q-52'/f'{site}-reference.npz';cp=P/f'{site}-source-reference.npz'
 check(hashlib.sha256(ref.read_bytes()).hexdigest()==o['input_npz_sha256'],'input SHA')
 check(hashlib.sha256(cp.read_bytes()).hexdigest()==o['source_checkpoint_sha256'],'checkpoint SHA')
 with np.load(ref) as x,np.load(cp) as y:
  fine=y['dynamic'];full=y['full'];st=y['static_negative'];base=x['final'];v=x['initial'];z=x['z'];A=x['area'];don=o['donor']
  check(np.array_equal(fine,full),'actual exact full/dynamic')
  check(hashlib.sha256(fine.astype('<f8').tobytes()).hexdigest()==o['final_sha256'],'actual result SHA')
  check(hashlib.sha256(base.astype('<f8').tobytes()).hexdigest()==o['closed_reference_final_sha256'],'closed baseline SHA')
  eq(float(np.abs(fine-st).sum()),o['difference_from_static_L1_m3'],1e-12,'static field diff')
  eq(float(np.abs(fine-base).sum()),o['field_change_vs_closed_L1_m3'],1e-12,'source field diff')
  eq(float(fine.sum()+y['donor_final'].sum()),float(v.sum()+don['volume_m3']),1e-6,'actual stock')
  last=o['dynamic']['rows'][-1];E=lambda w:float(np.sum(z*w+.5*w*w/A))
  st0=don['volume_m3'];stf=float(y['donor_final'][0]);A0=don['area_m2'];z0=don['bed_m']
  esc=z0*(stf-st0)+.5*(stf**2-st0**2)/A0
  Etot=3.71*1000*(E(fine)-E(v)+esc)+last['source_diss_J']+last['face_diss_J']
  eq(Etot,last['PE_residual_J'],.1,'actual energy independent')
  check(not np.array_equal(fine,st),'actual stale pruning differs')
  actual[site]=dict(field_static_L1_m3=o['difference_from_static_L1_m3'],stock_residual_m3=float(fine.sum()+y['donor_final'].sum()-v.sum()-don['volume_m3']),energy_reconstructed_residual_J=Etot)
out=dict(checks=n,worst=worst,actual=actual,model_sha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest())
(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
