"""Actual full 320-cell bounded controlled bridge experiments."""
from model import *

def init(index=8,mode='variable',seed=(.14,.33),moving=True):
 r,X,z,dry,T,u,*_=q109.setup(index,5000.);m=q109.m
 C=dry[:,:,None]*X['massFraction'];
 if mode in ('variable','variable_dry','dry_equal'):
  C=np.asarray(q113.perturb(C,m),float)
 Rs=Ri;Cps=cpi
 if mode=='dry_equal':Rs=np.full(6,r['Rd']);Cps=np.full(6,q108.CP)
 if mode=='uniform_wet':
  # Actual historical Q108 geometry for a uniform effective mixture control;
  # dry stock is a test equivalence not IX. Same actual Q101 bank.
  with np.load(D/'Q-108/cold_cloud-cells.npz') as f:
   q,z,bank,ground=[f[k].copy() for k in ('initial_q','z','bank','ground')]; assert np.array_equal(f['xyz'],m.xyz) and np.array_equal(f['area'],m.area)
  C=(q[:,:,0]-q[:,:,5])[...,None]*X['massFraction'];Rs=np.full(6,p.R);Cps=np.full(6,p.cp)
  return q,C,z,m,bank,ground,Rs,Cps,r
 cm,cz,cd,ct,cb,sup,ids=q101.inputs();assert np.array_equal(m.xyz,cm.xyz);bank=np.zeros(m.n);bank[ids]=cb[ids]
 if mode in ('variable_dry','dry_equal'):bank[:]=0
 if mode=='variable':T=np.column_stack((240.+25*m.xyz[:,0],210.+20*m.xyz[:,1]))
 if moving:u=np.stack((q113.velocity(m,8.5),q113.velocity(m,-5.1)),axis=1)
 d,rk,cp=coeff(C,Rs,Cps);W=bank[:,None]*np.asarray(seed)[None,:];s=d+W;over=np.column_stack((s.sum(axis=1),s[:,1]));q=np.zeros((m.n,2,8));q[:,:,0]=s;q[:,:,1:4]=s[:,:,None]*u;q[:,:,5]=W
 for i,k in np.ndindex(s.shape):
  kind='ice' if T[i,k]<=th.TM else 'liquid';pp=p if W[i,k]==0 else local_params(q[i,k],d[i,k],rk[i,k],cp[i,k],over[i,k]);v=float(th.th.sat_v(np.array([T[i,k]]),np.array([s[i,k]]),np.array([W[i,k]]),pp,kind)[0]);cond=W[i,k]-v
  q[i,k,6]=v;q[i,k,7]=cond if kind=='liquid' else 0.
  q[i,k,4]=cp[i,k]*T[i,k]+v*th.phase_enthalpy(T[i,k],'vapour',p)+cond*th.phase_enthalpy(T[i,k],kind,p)+.5*s[i,k]*np.sum(u[i,k]**2)
 q,_=geometry(q,C,z,Rs,Cps);ground=bank-W.sum(1);return q,C,z,m,bank,ground,Rs,Cps,r

def book(q,C,z,m,omega,Rs,Cps):
 q,a=geometry(q,C,z,Rs,Cps);A=m.area.astype(np.longdouble);stock=np.sum(A[:,None,None]*constituent(q,C),axis=0,dtype=np.longdouble);E=np.sum(A[:,None]*a['E'],axis=0,dtype=np.longdouble);J=np.sum(A[:,None]*q84.Jdensity(m,a['s'],a['u'],omega),axis=0,dtype=np.longdouble);return q,a,stock,E,J

def run(index=8,mode='variable',seconds=600.,dt=100.,seed=(.14,.33),moving=True,mixK=1000.,fall=True,omega=OMEGA):
 q,C,z,m,bank,ground,Rs,Cps,r=init(index,mode,seed,moving)
 if mode=='uniform_wet':seed=(.25,.55) # inherited Q108 archive, not requested initialization
 A=m.area.astype(np.longdouble);q,a,S0,E0,J0=book(q,C,z,m,omega,Rs,Cps);q0=q.copy();C0=C.copy();T0=a['T'].copy();u0=a['u'].copy();globalBank=float(A@bank);waterNorm=max(1.,globalBank);Jnorm=max(1.,float(S0[:,:6].sum())*m.radius*400);Enorm=float(abs(E0.sum()));stats=[];I={};samples=[];t=0.;par=np.zeros(4)
 # Actual dry Q115 entry and uniform-R/cp historical actual Q108 comparison.
 refq=q.copy();refC=C.copy();refT=T0.copy();refu=u0.copy()
 while t<seconds:
  h=min(dt,seconds-t);before=q.copy();beforeC=C.copy()
  q,C,ld=horizontal(q,C,z,m,h,omega,Rs,Cps)
  afterH=q.copy();afterHC=C.copy();
  if mixK or fall:q,C,vd=vertical(q,C,z,m,h,mixK,3e-6,fall,omega,Rs,Cps)
  else:vd=dict(mixMass=np.zeros(m.n),mixPacket=np.zeros((m.n,8)),mixDryPacket=np.zeros((m.n,6)),fallMass=np.zeros(m.n),fallPacket=np.zeros((m.n,8)),mixW=np.zeros(m.n),mixPhi=np.zeros(m.n),fallW=np.zeros(m.n),fallPhi=np.zeros(m.n),localE=0.)
  if mode in ('variable_dry','dry_equal') and mixK==0 and not fall:
   refC,refT,refu,_=q115.step(refC,refT,refu,z,m,h,omega,Rs,Cps)
   qa,aa=geometry(q,C,z,Rs,Cps);par=np.maximum(par,[np.max(abs(C-refC)),np.max(abs(aa['T']-refT)),np.max(abs(aa['u']-refu)),0.])
  if mode=='uniform_wet':
   refq,_=q108.step(refq,z,m,h,omega)
   if mixK or fall:
    refq,_,_=q114.vertical_mix(refq,z,m,h,mixK,omega);refq,_,_=q114.vertical_fall(refq,z,m,h,3e-6,omega,fall)
   refq,bref=q108.geometry(refq,z);qa,aa=geometry(q,C,z,Rs,Cps);par=np.maximum(par,[np.max(abs(q[:,:,0]-refq[:,:,0])),np.max(abs(aa['T']-bref['T'])),np.max(abs(aa['u']-bref['u'])),np.max(abs(q[:,:,4]-refq[:,:,4]))])
  for k in ('F','FX','FE','FJP','FJA','St','Si'):I[k]=I.get(k,0)+h*ld[k].astype(np.longdouble)
  for k in ('W','phi','phase'):I[k]=I.get(k,0)+ld[k].astype(np.longdouble)
  for k in ('mixMass','mixPacket','mixDryPacket','fallMass','fallPacket','mixW','mixPhi','fallW','fallPhi'):I[k]=I.get(k,0)+vd[k].astype(np.longdouble)
  q,a,S,E,J=book(q,C,z,m,omega,Rs,Cps);dS=S-S0;dE=E-E0;dJ=J-J0;torque=I['St'].sum(0)+I['Si'].sum(0)
  er=[float(np.max(abs(dS[:,:6].sum(0))/np.maximum(1,S0[:,:6].sum(0)))),float(abs(dS[:,6:].sum())/waterNorm),float(abs(dE.sum())/Enorm),float(abs(dJ.sum()-torque.sum())/Jnorm),float(abs(dE.sum()+omega*(dJ.sum()-I['St'].sum()))/Enorm),ld['localE'],ld['localJ'],ld['workProduct'],vd['localE']];assert max(er[:5])<2e-11,er
  stats.append([t+h,h,*er,ld['donor'],ld['ac'],ld['iterations']])
  if len(stats)==1:samples=[before,beforeC,afterH,afterHC,q.copy(),C.copy(),ld,vd]
  t+=h
 if mode in ('variable_dry','dry_equal'):assert max(par[:3])<1e-8,par
 if mode=='uniform_wet':assert max(par[:3])<1e-8 and par[-1]<1e-4,par
 # Canonical dry species actual stock exact before adding finite water; one
 # historical Q108 uniform parity controlled mass is explicitly NOT actual IX.
 kg=np.array([q113.snap[index]['drySpecies'][k]['kgM2'] for k in q113.species]);canon=None if mode=='uniform_wet' else float(np.max(abs(S0[:,:6].sum(0)-kg*A.sum())/np.maximum(1,kg*A.sum())))
 if canon is not None:assert canon<1e-12
 pressure=np.column_stack((a['Pb'],a['Pi']));gasMol=C@Rs+p.Rv*q[:,:,6];pv=pressure*p.Rv*q[:,:,6]/gasMol;dryPP=pressure[:,:,None]*C*Rs/gasMol[:,:,None];saturationErr=0.
 for kind,mask in [('ice',a['T']<=th.TM),('liquid',a['T']>th.TM)]:
  if np.any(mask):saturationErr=max(saturationErr,float(np.max(np.maximum(0.,pv[mask]-th.psat(a['T'][mask],kind)))))
 assert saturationErr<1e-7
 out=dict(index=index,age=r['age'],mode=mode,seconds=seconds,dt=dt,seed=list(seed),moving=moving,mixK=mixK,fall=fall,omega=omega,Rs=Rs.tolist(),Cps=Cps.tolist(),canonicalDryStockResidual=canon,bankKg=globalBank,bankCells=int(np.count_nonzero(bank)),groundWaterRetainedKg=float(A@ground),initialSpeciesKg=np.asarray(S0,float).tolist(),finalSpeciesKg=np.asarray(S,float).tolist(),maxResidual=np.asarray(stats)[:,2:11].max(0).tolist(),parity=par.tolist(),maxSaturationExcessPa=saturationErr,finalO2PartialPa=[float(dryPP[:,:,3].min()),float(dryPP[:,:,3].max())],finalT=[float(a['T'].min()),float(a['T'].max())],finalWindRMS=[float(np.sqrt(A@np.sum(a['u'][:,k]**2,axis=1)/A.sum())) for k in range(2)],fallKg=float(A@I['fallMass']),mixKg=float(A@I['mixMass']),initialR=[float((C0@Rs/C0.sum(-1)).min()),float((C0@Rs/C0.sum(-1)).max())],finalR=[float((C@Rs/C.sum(-1)).min()),float((C@Rs/C.sum(-1)).max())])
 fields=dict(q0=q0,C0=C0,q=q,C=C,T0=T0,T=a['T'],area=m.area,xyz=m.xyz,z=z,edges=np.column_stack((m.l,m.r)),bank=bank,ground=ground,stats=np.asarray(stats),dryPP=dryPP,pv=pv,**{'I_'+k:np.asarray(v,float) for k,v in I.items()})
 sample=dict(before=samples[0],beforeC=samples[1],afterH=samples[2],afterHC=samples[3],after=samples[4],afterC=samples[5],**{'h_'+k:v for k,v in samples[6].items() if isinstance(v,np.ndarray)},**{'v_'+k:v for k,v in samples[7].items() if isinstance(v,np.ndarray)})
 return out,fields,sample

def archive(name,X):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(X.items()):
   v=np.asarray(v);assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f.read_bytes()))

def main():
 configs=[dict(mode='variable_dry',mixK=0.,fall=False,seconds=300.),dict(mode='dry_equal',mixK=0.,fall=False,seconds=300.),dict(mode='uniform_wet',seconds=300.),dict(seconds=300.),dict(seconds=300.,dt=50.),dict(seconds=300.,mixK=0.,fall=False),dict(index=6,seconds=173.,dt=67.,seed=(.08,.22),omega=-5.4e-5)]
 output=[]
 for i,c in enumerate(configs):
  r,f,s=run(**c);r['archives']=[archive(f'case-{i}.npz',f),archive(f'case-{i}-stage.npz',s)];output.append(r);print(i,r['mode'],r['parity'],r['maxResidual'],r['fallKg'],flush=True)
  (P/'results.json').write_text(json.dumps(dict(scope='Q115+Q108/Q114 bounded dry species and water bridge; no optics, no IX',modelSha=sha((P/'model.py').read_bytes()),experimentSha=sha(Path(__file__).read_bytes()),cases=output),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
