from pathlib import Path
import sys,json,time,numpy as np
import kinetics as K
P=Path(__file__).resolve().parent;D=P.parent
from experiment import write_npz,sha

def main():
 name=sys.argv[1];case=sys.argv[2];n=float(sys.argv[3]);seconds=float(sys.argv[4]);alpha=float(sys.argv[5]) if len(sys.argv)>5 else 1.;dt=200.;src=D/'Q-132'/(case+'-stage1.npz');f=np.load(src);q=f['pre_q'].copy();s=f['pre_s'].copy();t=float(f['record'][1]-.5*f['record'][0]);day=json.load(open(D/'Q-132'/(case+'.json')))['case']['day'];m,z,*_=K.C.q101.inputs();q0=q.copy();s0=s.copy();N,Ng=K.init_n(q,z,n);N0=N.copy();G0=Ng.copy();A=m.area
 # exact original Q83 solar phase via actual Q132 absolute forcing helper
 import importlib.util
 sp=importlib.util.spec_from_file_location('q132drive',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive);records=drive.forcing_at(seconds,dt,day,t)
 def book(a,b):
  with K.scoped():return K.C.book(a,b,z,m,K.C.OMEGA)[2]
 def globe(c):return A.astype(np.longdouble)@c.astype(np.longdouble)
 B=globe(book(q,s));totalN=float(globe(N.sum(axis=(1,2))+Ng));toa=0.;terrain=0.;steps=[];events=[];archive=[];failure=None
 def stats(q,s,N,Ng,record,di,ev):
  _,g=K.geom(q,z);pb=np.column_stack((g['Pb'],g['Pi']));v=q[:,:,6];pv=pb*K.p.Rv*v/(K.p.R*(q[:,:,0]-q[:,:,5])+K.p.Rv*v);T=g['T'];es=np.empty_like(T)
  for kind,mask in [('ice',T<=K.th.TM),('liquid',T>K.th.TM)]:
   if np.any(mask):es[mask]=K.th.psat(T[mask],kind)
  R=pv/es;I=K.Q.constituent(q)[:,:,2];mx=np.unravel_index(R.argmax(),R.shape);active=N[:,:,2];rr=np.array([K.M.radius(float(i),float(a),.8e-6) for i,a in zip(I[I>0],active[I>0])]);b=globe(book(q,s));error=b-B;error[2]-=toa;error[3]-=terrain;den=np.maximum(1.,abs(B));res=np.asarray(abs(error)/den,float);nerr=abs(float(globe(N.sum(axis=(1,2))+Ng))-totalN)/max(1.,totalN)
  return [record[1]+.5*record[0],float(R.max()),*map(float,mx),float(T[mx]),float(I.max()),float(globe(I.sum(axis=1))),float(globe(active.sum(axis=1))),float(rr.max()) if len(rr) else 0.,float(globe(s[:,0])),*res,float(nerr),float(di['horizontalResidual'][4]),float(di['horizontalResidual'][5]),float(len(ev))]
 for j,rec in enumerate(records):
  qq,ss,nn,gg=q.copy(),s.copy(),N.copy(),Ng.copy()
  try:r,u,V,W,led,di,ev,ml,fr=K.step(q,s,N,Ng,z,m,rec,K.C.OMEGA,n=n,alpha=alpha)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert all(np.array_equal(a,b) for a,b in [(qq,q),(ss,s),(nn,N),(gg,Ng)]);failure=dict(record=rec,message=str(e),type=type(e).__name__,inputUnchanged=True);break
  toa+=float(globe(led['ASR']-led['OLR']));terrain+=float(rec[0]*np.sum(led['h_St'],dtype=np.longdouble));q,s,N,Ng=r,u,V,W;row=stats(q,s,N,Ng,rec,di,ev);steps.append(row);assert max(row[10:15])<2e-10
  # Every accepted step: no phase leak across physical operator handoffs. q8
  # horizontal phase_delta identical frozen species, and only micro V changes.
  assert np.max(abs(led['h_phase_delta']))<1e-12;assert np.array_equal(fr[:,:,:6],q[:,:,:6]);assert np.array_equal(fr[:,:,7],q[:,:,7]);assert np.max(abs(ml['dq'][:,:,:6]))==0
  if n==0:assert not np.any(K.Q.constituent(q)[:,:,2]) and not np.any(N)
  if len(ev):events.extend([list([j,*v]) for v in ev.tolist()])
  print(name,j,row[:10], 'res',row[10:15],flush=True)
  if j==0 or len(ev) or j==len(records)-1:
   a=dict(record=np.asarray(rec),q0=qq,s0=ss,N0=nn,Ng0=gg,q=q,s=s,N=N,Ng=Ng,frozen=fr,events=ev,**led,phaseWork=ml['work'],phasePhi=ml['phi'],phaseE=ml['dE'],phaseDq=ml['dq']);archive.append(write_npz(P/(name+f'-step{j}.npz'),a))
  if j%9==8 or j==0:write_npz(P/(name+'-checkpoint.npz'),dict(q=q,s=s,N=N,Ng=Ng,stats=np.array(steps)))
 assert steps
 ar=write_npz(P/(name+'-summary.npz'),dict(q0=q0,s0=s0,N0=N0,Ng0=G0,q=q,s=s,N=N,Ng=Ng,stats=np.array(steps),events=np.array(events).reshape(-1,11)))
 (P/(name+'-checkpoint.npz')).unlink(missing_ok=True);out=dict(name=name,case=case,n=n,alpha=alpha,source=str(src.relative_to(D)),sourceSHA=sha(src),start=t,requested=t+seconds,accepted=steps[-1][0],steps=len(steps),failure=failure,archives=[ar,*archive],totalN=totalN,toa=toa,terrain=terrain,final=steps[-1],cols=['time','peakS','maxSCell','maxSLayer','maxST','maxI','globalIce','globalActiveN','maxRadius','groundW','dryRes','waterRes','energyRes','axialRes','numberRes','horizontalSupersatPa','cloudSatErr','phaseEvents'],events=events)
 (P/(name+'.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('FINISHED',name,out['accepted'],failure,flush=True)
if __name__=='__main__':main()
