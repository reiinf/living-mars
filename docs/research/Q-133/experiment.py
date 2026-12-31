"""Matched actual Q127 states, full 320-cell coupled cloud trajectories."""
from model import *
q109=q121.q109;q113=q121.q113;q108=q121.q108
prior=json.loads((D/'Q-127/results.json').read_text())
def init(i):
 c=prior['cases'][i];m=q109.m
 with np.load(D/'Q-127'/c['archives'][0]['name'],allow_pickle=False) as f:
  q,C,s,z,bank=[f[k].copy() for k in ('initial_q','initial_C','initial_s','z','bank')];assert np.array_equal(f['xyz'],m.xyz) and np.array_equal(f['area'],m.area)
 return q,C,s,z,m,bank,np.array(c['Rs']),np.array(c['Cps']),c

def snap(q,C,s,z,m,omega,Rs,Cps):
 q,a,B,J,Jg=q127.book(q,C,s,z,m,omega,Rs,Cps);return dict(q=q.copy(),C=C.copy(),s=s.copy(),T=a['T'],E=a['E'],h=a['h'],Pi=a['Pi'],J=J,groundJ=Jg,book=B,species=q121.constituent(q,C))

def archive(name,fields):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(fields.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000,(f,f.stat().st_size)
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f.read_bytes()))

def legacy_step(q,s,z,m,record,omega,c,mode):
 # Actual independent original Q114 fixed-mixture source/phase and momentum
 # path, replace ONLY actual Q130 batch heat as called. No variable state
 # is routed through it, strictly legacy numerical control.
 dt=record[0];K=c['K'];r=c['r'];k=c['k'];fall=c['fall'];settle=c['settle'];q,_,_=q114.vertical_mix(q,z,m,dt,K,omega);q,_,_=q114.vertical_fall(q,z,m,dt,r,omega,fall);S,mu,_=sun_angles(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);sa,la,sc=MODES[mode];q,s,F,_=q130.heat(q,s,z,S,mu,alb,dt,sw_active=sa,lw_active=la,scattering=sc);q,s,_,_=q114.ground_exchange(q,s,z,m,dt,k,r,settle,omega);q,_=q108.step(q,z,m,dt,omega);return q,s,F

def run(i,cloud_mode='both',seconds=200.,dt=100.,omega=None):
 q,C,s,z,m,bank,Rs,Cps,source=init(i);omega=source['omega'] if omega is None else omega;A=m.area.astype(np.longdouble);initial=snap(q,C,s,z,m,omega,Rs,Cps);B0=A@initial['book'].astype(np.longdouble);denom=np.maximum(1.,abs(B0));denom[-1]=max(1.,B0[:6].sum()*m.radius*400);records=q83.forcing(seconds,dt,day=300. if source['age'] is None else source['age']);I={};stats=[];first=None;refq=q.copy();refC=C.copy();refs=s.copy();legacy=source['case'].startswith('legacy');clearCompare=cloud_mode=='clear' or not np.any(bank);par=np.zeros(4);parClear=np.zeros(4);maxr=np.zeros(10);maxlocal=np.zeros(9);maxinterfaces=np.zeros(8);diag=[];op=[]
 for j,rec in enumerate(records):
  before=snap(q,C,s,z,m,omega,Rs,Cps) if j==0 else None
  q,C,s,led,d,spect=step(q,C,s,z,m,rec,omega,Rs,Cps,K=source['K'],r=source['r'],k=source['k'],fall=source['fall'],settle=source['settle'],cloud_mode=cloud_mode);now=snap(q,C,s,z,m,omega,Rs,Cps)
  if legacy:
   refq,refs,F=legacy_step(refq,refs,z,m,rec,omega,source,cloud_mode);refq,refa=q108.geometry(refq,z);par=np.maximum(par,[np.max(abs(q[:,:,0]-refq[:,:,0])),np.max(abs(now['T']-refa['T'])),np.max(abs(q[:,:,1:4]/q[:,:,0,None]-refq[:,:,1:4]/refq[:,:,0,None])),np.max(abs(s-refs))]);assert np.max(par[:3])<1e-8 and par[3]<1e-3,par
  if clearCompare:
   # Direct actual Q127 transparent gas-only source and full integrated state;
   # no fixed-mixture overwrite even when old frozen-control case is also tested.
   if j==0:clearq=initial['q'].copy();clearC=initial['C'].copy();clears=initial['s'].copy()
   clearq,clearC,clears,_,_=q127.step(clearq,clearC,clears,z,m,rec,omega,Rs,Cps,K=source['K'],r=source['r'],k=source['k'],fall=source['fall'],settle=source['settle'],radiation=True);cq,ca=q121.geometry(clearq,clearC,z,Rs,Cps);parClear=np.maximum(parClear,[np.max(abs(C-clearC)),np.max(abs(now['T']-ca['T'])),np.max(abs(q[:,:,1:4]/q[:,:,0,None]-ca['u'])),np.max(abs(s-clears))]);assert np.max(parClear[:3])<1e-8 and parClear[3]<1e-3,parClear
  for key,val in led.items():
   if not isinstance(val,np.ndarray) or key in ('xd','xc','xw','pr','N','settleRate','settleV','settleKn','settleRe','groundActive','qlocal','Clocal','slocal','cloudTau','cloudDiag','cloudPostDiag','cloudFinalDiag'):continue
   v=np.asarray(val,np.longdouble)
   if key in ('h_F','h_FX','h_FE','h_FJP','h_FJA','h_St','h_Si'):v=v*rec[0]
   I[key]=I.get(key,0)+v
  diag.append(np.stack([led[k] for k in ('cloudDiag','cloudPostDiag','cloudFinalDiag')],axis=0));op.append([led['xc'].min(),led['xc'].max(),led['xw'].min(),led['xw'].max(),led['pr'].min(),led['pr'].max(),led['N'].min(),led['N'].max()])
  B=A@now['book'].astype(np.longdouble);dB=B-B0;toa=A@(I['ASR']-I['OLR']);terrain=I['h_St'].sum(dtype=np.longdouble);dB[-2]-=toa;dB[-1]-=terrain;err=np.asarray(abs(dB)/denom,float);inertial=float(abs(dB[-2]+omega*dB[-1])/max(1.,abs(B0[-2]+omega*B0[-1])));maxr=np.maximum(maxr,np.r_[err,inertial]);assert max(maxr)<2e-11
  maxlocal=np.maximum(maxlocal,d['local']);maxinterfaces=np.maximum(maxinterfaces,d['interfaces']);stats.append([j,rec[0],rec[1],*err,inertial,*d['local'],*d['interfaces'],d['donor'],d['ac'],d['iterations']])
  if before is not None:first=dict(record=rec,**{'pre_'+k:v for k,v in before.items()},**{'post_'+k:v for k,v in now.items()},**{k:v for k,v in led.items() if isinstance(v,np.ndarray)}) ;sample=spect
 final=snap(q,C,s,z,m,omega,Rs,Cps);weighted=lambda x:np.asarray(np.tensordot(A,x,axes=(0,0)),float).tolist();Ts,Td,L=ground.surface_decode(s,p,CS,CD);dg=np.array(diag);positive=dg[...,0]>1e-12;pp=dg[positive];counts=np.sum(pp[:,20:27],axis=0).astype(int).tolist() if len(pp) else [0]*7;matches=int(np.sum(np.all(pp[:,20:27]==1,axis=1)&(pp[:,18]==1))) if len(pp) else 0;canon=None
 if source['age'] is not None:
  kg=np.array([q113.snap[source['index']]['drySpecies'][k]['kgM2'] for k in q113.species]);canon=float(np.max(abs(B0[:6]-kg*A.sum())/np.maximum(1.,kg*A.sum())));assert canon<1e-12
 out=dict(source=i,case=source['case'],index=source['index'],age=source['age'],seconds=seconds,dt=dt,omega=omega,mode=cloud_mode,scope='conditional_frozen',K=source['K'],r=source['r'],k=source['k'],fall=source['fall'],settle=source['settle'],Rs=Rs.tolist(),Cps=Cps.tolist(),canonicalDryStockResidual=canon,bankKg=float(A@bank),initialSpeciesKg=weighted(initial['species']),finalSpeciesKg=weighted(final['species']),initialSurfaceWaterKg=float(A@initial['s'][:,0]),finalSurfaceWaterKg=float(A@s[:,0]),finalSurfaceT=[float(Ts.min()),float(Ts.max())],finalWindRMS=[float(np.sqrt(A@np.sum((q[:,:,1:4]/q[:,:,0,None])[:,j]**2,axis=1)/A.sum())) for j in range(2)],opticalRange=[np.min(op,axis=0).tolist(),np.max(op,axis=0).tolist()],Q131=dict(positiveRows=int(positive.sum()),labSupported=int(np.sum(pp[:,18]==1)) if len(pp) else 0,gateCounts=counts,fullSampleMatches=matches,cloudMassRange=[float(pp[:,0].min()),float(pp[:,0].max())] if len(pp) else None,tauSWRange=[float(pp[:,14].min()),float(pp[:,14].max())] if len(pp) else None,sampleStressRange=[float(pp[:,17].min()),float(pp[:,17].max())] if len(pp) else None),residuals=maxr.tolist(),localResiduals=maxlocal.tolist(),interfaceResiduals=maxinterfaces.tolist(),legacyParity=par.tolist() if legacy else None,clearParity=parClear.tolist() if clearCompare else None,globalInitialBook=np.asarray(B0,float).tolist(),globalFinalBook=np.asarray(B,float).tolist(),flows={k:weighted(v) for k,v in I.items() if v.shape[0]==m.n},angularTerrain=float(I['h_St'].sum()))
 fields=dict(**{'initial_'+k:v for k,v in initial.items()},**{'final_'+k:v for k,v in final.items()},**{'I_'+k:np.asarray(v,float) for k,v in I.items()},area=m.area,xyz=m.xyz,z=z,bank=bank,edges=np.column_stack((m.l,m.r)),stats=np.array(stats),cloudDiagAll=dg,op=np.asarray(op),records=np.asarray(records))
 return out,fields,first,sample

def main():
 configs=[(0,'both',100.,100.),(1,'both',100.,100.),(2,'both',200.,100.),(3,'both',200.,100.),(5,'clear',200.,100.),(5,'both',200.,100.),(5,'sw_only',200.,100.),(5,'lw_abs',200.,100.),(7,'both',173.,67.)]
 output=[]
 for j,c in enumerate(configs):
  out,f,s,sp=run(*c);out['archives']=[archive(f'case-{j}.npz',f),archive(f'case-{j}-stage.npz',s),archive(f'case-{j}-spectral.npz',sp)];output.append(out);print(j,out['case'],out['mode'],out['residuals'],out['legacyParity'],out['clearParity'],out['Q131'],flush=True)
  (P/'results.json').write_text(json.dumps(dict(scope='Q127 variable full sphere with actual Q125/Q130 conditional frozen-cloud optics and Q131 support diagnostic, no IX',modelSha=sha((P/'model.py').read_bytes()),experimentSha=sha(Path(__file__).read_bytes()),cases=output,cloudColumns=COL),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
