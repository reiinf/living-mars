"""Bounded actual first integrated variable-composition sphere stages."""
from model import *
q109=q121.q109;q113=q121.q113

def init(case='actual_cold',index=8):
 m=q109.m;r,X,z,dry,T,u,*_=q109.setup(index,5000.);Rs=Ri;Cps=cpi
 if case in ('legacy_dry','legacy_wet'):
  # Historical moving dry mixture fixed Q59/Q114 numerical control, no claim
  # its mass is a canonical IX stock. Actual archived q8, ground, and mesh.
  ar='dry_heat' if case=='legacy_dry' else 'cold_surface'
  with np.load(D/'Q-114'/f'{ar}-cumulative.npz') as f:
   q,s,z,bank=[f[k].copy() for k in ('initial_q','initial_s','z','bank')];assert np.array_equal(f['xyz'],m.xyz) and np.array_equal(f['area'],m.area)
  r7,X7,*_=q109.setup(7,5000.);C=(q[:,:,0]-q[:,:,5])[...,None]*X7['massFraction'];Rs=np.full(6,p.R);Cps=np.full(6,p.cp)
  return q,C,s,z,m,bank,Rs,Cps,None
 if case=='actual_cold':
  ar=3 if index==8 else 6
  with np.load(D/'Q-121'/f'case-{ar}.npz') as f:
   q,C,z,bank,g,T0=[f[k].copy() for k in ('q0','C0','z','bank','ground','T0')];assert np.array_equal(f['xyz'],m.xyz) and np.array_equal(f['area'],m.area)
  # Actual prior Q121 dry composition and finite initial conditional water.
  s=ground.surface_state(g,T0[:,0],T0[:,0],m,p,CS,CD)
 else:
  if case not in ('actual_warm','source_off','actual_dry'):raise ValueError('known case')
  C=dry[:,:,None]*X['massFraction'];C=np.asarray(q113.perturb(C,m),float);d,R,cp=q121.coeff(C,Rs,Cps)
  cm,_,_,_,cb,_,ids=q101.inputs();assert np.array_equal(cm.xyz,m.xyz);bank=np.zeros(m.n);bank[ids]=cb[ids]
  if case=='actual_dry':bank[:]=0
  else:T[:,0]=267.;T[:,1]=245.
  u=np.stack((q113.velocity(m,1.3),q113.velocity(m,-.6)),axis=1);q=np.zeros((m.n,2,8));q[:,:,0]=d;q[:,:,1:4]=d[:,:,None]*u;q[:,:,4]=cp*T+.5*d*np.sum(u*u,axis=2);s=ground.surface_state(bank,T[:,0],T[:,0],m,p,CS,CD)
 q,_=q121.geometry(q,C,z,Rs,Cps);assert np.max(abs(q[:,:,5].sum(1)+s[:,0]-bank))<1e-12
 return q,C,s,z,m,bank,Rs,Cps,r

def snap(q,C,s,z,m,omega,Rs,Cps):
 q,a,B,J,Jg=book(q,C,s,z,m,omega,Rs,Cps);return dict(q=q.copy(),C=C.copy(),s=s.copy(),T=a['T'],E=a['E'],h=a['h'],Pi=a['Pi'],J=J,groundJ=Jg,book=B,species=q121.constituent(q,C))

def archive(name,fields):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(fields.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f.read_bytes()))

def run(case='actual_cold',index=8,seconds=300.,dt=100.,omega=OMEGA,K=1000.,r=3e-6,k=3e-7,radiation=True,mode='trace_gas_only',fall=True,settle=True,horizontal=True):
 q,C,s,z,m,bank,Rs,Cps,source=init(case,index);A=m.area.astype(np.longdouble);initial=snap(q,C,s,z,m,omega,Rs,Cps);B0=A@initial['book'].astype(np.longdouble);denom=np.maximum(1.,abs(B0));denom[-1]=max(1.,B0[:6].sum()*m.radius*400);records=q83.forcing(seconds,dt,day=300. if source is None else source['age']);I={};stats=[];stages=[];parity=np.zeros(4);refq=q.copy();refs=s.copy();legacy=case.startswith('legacy');opMin=np.full(3,np.inf);opMax=np.zeros(3);maxr=np.zeros(10);maxlocal=np.zeros(9);maxinterfaces=np.zeros(8)
 for j,rec in enumerate(records):
  before=snap(q,C,s,z,m,omega,Rs,Cps) if j==0 else None
  q,C,s,led,d=step(q,C,s,z,m,rec,omega,Rs,Cps,K=K,r=r,k=k,radiation=radiation,mode=mode,fall=fall,settle=settle,horizontal=horizontal);now=snap(q,C,s,z,m,omega,Rs,Cps)
  if legacy:
   refq,refs,refled,_=q114.step(refq,refs,z,m,rec,omega,K=K,r=r,k=k,radiation=radiation,fall=fall,settle=settle,horizontal=horizontal,p0=p);refq,refa=q108.geometry(refq,z);parity=np.maximum(parity,[np.max(abs(q[:,:,0]-refq[:,:,0])),np.max(abs(now['T']-refa['T'])),np.max(abs(q[:,:,1:4]/q[:,:,0,None]-refq[:,:,1:4]/refq[:,:,0,None])),np.max(abs(s-refs))]);
   # Q114's fixed known optical mixture equals actual IX age150.283. Only tiny
   # float discrepancies from species-summed EOS and Rv molar approximation;
   # no physical equality claimed for actual variable composition.
   if np.max(parity[:3])>1e-8 or parity[3]>1e-3:raise AssertionError(('legacy parity',parity))
  for key,val in led.items():
   if not isinstance(val,np.ndarray) or key in ('xd','xc','xw','pr','N','settleRate','settleV','settleKn','settleRe','groundActive','qlocal','Clocal','slocal'):continue
   v=np.asarray(val,np.longdouble)
   if key in ('h_F','h_FX','h_FE','h_FJP','h_FJA','h_St','h_Si'):v=v*rec[0]
   I[key]=I.get(key,0)+v
  if radiation:
   opMin=np.minimum(opMin,[led['xc'].min(),led['xw'].min(),led['pr'].min()]);opMax=np.maximum(opMax,[led['xc'].max(),led['xw'].max(),led['pr'].max()])
  B=A@now['book'].astype(np.longdouble);dB=B-B0;toa=A@(I['ASR']-I['OLR']);terrain=I['h_St'].sum(dtype=np.longdouble);dB[-2]-=toa;dB[-1]-=terrain;err=np.asarray(abs(dB)/denom,float);inertial=float(abs(dB[-2]+omega*dB[-1])/max(1.,abs(B0[-2]+omega*B0[-1])));maxr=np.maximum(maxr,np.r_[err,inertial]);assert max(maxr)<2e-11
  maxlocal=np.maximum(maxlocal,d['local']);maxinterfaces=np.maximum(maxinterfaces,d['interfaces']);stats.append([j,rec[0],rec[1],*err,inertial,*d['local'],*d['interfaces'],d['donor'],d['ac'],d['iterations']])
  if before is not None:stages.append(dict(record=rec,**{'pre_'+k:v for k,v in before.items()},**{'post_'+k:v for k,v in now.items()},**{k:v for k,v in led.items() if isinstance(v,np.ndarray)}))
 final=snap(q,C,s,z,m,omega,Rs,Cps);weighted=lambda x:np.asarray(np.tensordot(A,x,axes=(0,0)),float).tolist();Ts,Td,L=ground.surface_decode(s,p,CS,CD)
 canon=None
 if source is not None:
  kg=np.array([q113.snap[index]['drySpecies'][k]['kgM2'] for k in q113.species]);canon=float(np.max(abs(B0[:6]-kg*A.sum())/np.maximum(1.,kg*A.sum())));assert canon<1e-12
 out=dict(case=case,index=index,age=None if source is None else source['age'],seconds=seconds,dt=dt,omega=omega,K=K,r=r,k=k,radiation=radiation,mode=mode,fall=fall,settle=settle,horizontal=horizontal,Rs=Rs.tolist(),Cps=Cps.tolist(),canonicalDryStockResidual=canon,bankKg=float(A@bank),initialSpeciesKg=weighted(initial['species']),finalSpeciesKg=weighted(final['species']),initialSurfaceWaterKg=float(A@initial['s'][:,0]),finalSurfaceWaterKg=float(A@s[:,0]),finalSurfaceT=[float(Ts.min()),float(Ts.max())],finalWindRMS=[float(np.sqrt(A@np.sum((q[:,:,1:4]/q[:,:,0,None])[:,j]**2,axis=1)/A.sum())) for j in range(2)],opticalRange=[opMin.tolist(),opMax.tolist()] if radiation else None,residuals=maxr.tolist(),localResiduals=maxlocal.tolist(),interfaceResiduals=maxinterfaces.tolist(),parity=parity.tolist(),globalInitialBook=np.asarray(B0,float).tolist(),globalFinalBook=np.asarray(B,float).tolist(),flows={k:weighted(v) for k,v in I.items() if v.shape[0]==m.n},angularTerrain=float(I['h_St'].sum()))
 fields=dict(**{'initial_'+k:v for k,v in initial.items()},**{'final_'+k:v for k,v in final.items()},**{'I_'+k:np.asarray(v,float) for k,v in I.items()},area=m.area,xyz=m.xyz,z=z,bank=bank,edges=np.column_stack((m.l,m.r)),stats=np.array(stats))
 return out,fields,stages[0]

def main():
 configs=[dict(case='legacy_dry',seconds=200.,K=0.,k=0.,fall=False,settle=False),dict(case='legacy_wet',seconds=200.),dict(case='actual_dry',index=0,seconds=200.,k=0.,K=0.,fall=False,settle=False),dict(case='actual_warm',seconds=300.),dict(case='source_off',seconds=300.,k=0.),dict(case='actual_cold',seconds=300.),dict(case='actual_cold',seconds=300.,dt=50.),dict(case='actual_cold',index=6,seconds=173.,dt=67.,omega=-5.4e-5)]
 output=[]
 for i,c in enumerate(configs):
  out,f,s=run(**c);out['archives']=[archive(f'case-{i}.npz',f),archive(f'case-{i}-stage.npz',s)];output.append(out);print(i,out['case'],out['residuals'],out['parity'],out['flows']['evaporated'],out['flows']['ice_settled'],flush=True)
  (P/'results.json').write_text(json.dumps(dict(scope='Q121 coupled with Q89 finite composition gas-only radiation and Q45 ground actual operator, no IX',modelSha=sha((P/'model.py').read_bytes()),experimentSha=sha(Path(__file__).read_bytes()),cases=output),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
