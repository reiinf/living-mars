"""Actual distinct local cell phase-only controlled comparison, no imposed vapor/heat."""
import provider as V
import phase_event as E
import numpy as np,json,hashlib,time
P=V.P;D=V.D;K=V.K;m,z,*_=K.C.q101.inputs();src=D/'Q-180/hybrid-state-05.npz';f=np.load(src);q,I,N,U=[f[k]for k in ('q','I','N','U')];_,g=K.K138.geom(q,z,K.p);T=g['T'];Pa=np.column_stack((g['Pb'],g['Pi']));d=q[:,:,0]-q[:,:,5];W=q[:,:,5];S=np.zeros_like(T);mask=T<=273.16
for c,l in np.argwhere(mask):S[c,l]=K.M.pv(Pa[c,l],d[c,l],W[c,l]-I[c,l].sum())/K.M.psat(T[c,l])
active=np.any(I>0,axis=2);sel=[]
def choose(label,a):
 c=int(np.argmax(a)); 
 if c not in [x[1]for x in sel]:sel.append((label,c))
choose('max-lower-ice',I[:,0].sum(axis=1));choose('max-upper-ice',I[:,1].sum(axis=1));choose('warm-active',np.where(active,T,-1).max(axis=1));choose('most-undersaturated-active',np.where(active,-S,-1e30).max(axis=1));choose('supersaturated-active',np.where(active,S,-1e30).max(axis=1))
# Actual shortest instantaneous depletion candidates explicitly selected
# from the immutable opening scan; include a distinct physical receiver.
for label,c in [('fastest-descending',256),('second-fastest-cell',259),('substantial-active-event',84)]:
 if c not in [x[1]for x in sel]:sel.append((label,c))
w,_=K.weights(.1,3);out=[];ar={}
for label,c in sel:
 args=[x[c:c+1].copy()for x in (q,I,N,U)];zz=z[c:c+1]
 prev=K.phase(*args,zz,200.,1.,w,False)
 for mode,dt in [('old',200),('implicit',50),('event',200),('event',50),('event',25),('event',12.5)]:
  st=time.monotonic()
  if mode=='old':x=prev;meta={}
  else:x=E.phase(*args,zz,200.,1.,w,False,subdt=dt,method=mode);meta=x[-1];x=x[:-1]
  qq,ii,nn,uu,di,rel,born=x;assert np.array_equal(qq[:,:,:6],args[0][:,:,:6]);assert np.min(ii)>=0 and np.min(nn)>=0 and np.min(uu)>=0;assert np.max(abs(qq[:,:,5]-qq[:,:,6]-ii.sum(axis=2)))<1e-14
  o0=args[2].reshape(1,2,2,3).sum(axis=(1,3))+args[3].sum(axis=(1,3));o1=nn.reshape(1,2,2,3).sum(axis=(1,3))+uu.sum(axis=(1,3));nr=float(np.max(abs(o1-o0)/np.maximum(1,abs(o0))));assert nr<2e-12
  key=f'{c}_{mode}_{dt}';ar[key+'_q']=qq;ar[key+'_I']=ii;ar[key+'_N']=nn;ar[key+'_U']=uu;ar[key+'_release']=rel;ar[key+'_born']=born
  for k,v in meta.items():ar[key+'_'+k]=v
  ev=meta.get('phaseEventTime',np.full_like(ii,-1.));o=dict(cell=c,label=label,mode=mode,subdt=dt,initialT=T[c].tolist(),initialR=K.radius(args[1],args[2])[0].tolist(),initialS=S[c].tolist(),initialIce=args[1][0].sum(axis=1).tolist(),finalIce=ii[0].sum(axis=1).tolist(),releasedN=float(rel.sum()),originResidual=nr,events=int(np.count_nonzero(ev>=0)),minEvent=float(ev[ev>=0].min()) if np.any(ev>=0)else None,maxEvent=float(ev.max()) if np.any(ev>=0)else None,evals=int(meta.get('phaseEventEval',np.zeros_like(ii)).sum()),wall=time.monotonic()-st);out.append(o);print(c,label,mode,dt,o['finalIce'],o['releasedN'],o['events'],o['wall'],flush=True)
 for k,x in zip(('q','I','N','U'),args):ar[f'{c}_opening_{k}']=x
np.savez_compressed(P/'local.npz',**ar);assert (P/'local.npz').stat().st_size<=800000
(P/'local.json').write_text(json.dumps(dict(source=str(src.relative_to(D)),sourceSHA=hashlib.sha256(src.read_bytes()).hexdigest(),cases=out,archiveSHA=hashlib.sha256((P/'local.npz').read_bytes()).hexdigest()),indent=2,allow_nan=False)+'\n')
