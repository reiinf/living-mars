from model import *
import json,hashlib,io,zipfile
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-133/results.json').read_text());m=q121.q109.m;A=m.area.astype(np.longdouble)
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def initial(q,mode):
 n=np.zeros(q.shape[:2]+(2,));g=np.zeros(len(q))
 if mode=='uniform':n[:,:,0]=2e9*q[:,:,0]/100
 elif mode=='donor':
  # Finite localized stock; choose actual largest cloud cell across layers.
  i,j=np.unravel_index(ice(q).argmax(),ice(q).shape);n[i,j,0]=2e10;g[i]=2e10
 elif mode!='zero':raise ValueError(mode)
 return n,g
def book(n,g):return float(A@(n.sum(axis=(1,2))+g))
def metrics(n,g,led,B0):
 b=book(n,g);assert abs(b-B0)<=1e-13*max(1,B0)
 return dict(totalNumber=b,groundNumber=float(A@g),airFree=float(A@n[:,:,0].sum(1)),airActive=float(A@n[:,:,1].sum(1)),fallNumber=float(A@led['fallN']),settleNumber=float(A@led['settleN']),unassigned=int(led['unassigned'].sum()),numberRelativeError=abs(b-B0)/max(1,B0),maxRadiusM=float(led['radius'].max()),numberFluxAbs=float(np.abs(led['numberFace']).sum()))
def live(idx,mode,name):
 c=prior['cases'][idx];x=np.load(D/'Q-133'/f'case-{idx}.npz');q,C,s,z,records=[x[k].copy() for k in ('initial_q','initial_C','initial_s','z','records')];n,g=initial(q,mode);B0=book(n,g);logs=[];files=[];q0=q.copy();C0=C.copy();s0=s.copy()
 for j,rec in enumerate(records):
  nb=n.copy();gb=g.copy();q,C,s,n,g,L=step(q,C,s,n,g,z,m,rec,c);logs.append(metrics(n,g,L,B0))
  files.append(save(f'{name}-{j}.npz',dict(**L,n0=nb,g0=gb,n1=n,g1=g,record=rec,area=m.area,edges=np.column_stack((m.l,m.r)),q=q,C=C,s=s)))
 # Actual Q133 trajectory parity: number does not introduce heat or stock.
 par=[np.max(abs(q-x['final_q'])),np.max(abs(C-x['final_C'])),np.max(abs(s-x['final_s']))]
 assert max(par)<1e-7,par
 return dict(name=name,source=f'Q-133/case-{idx}.npz',mode=mode,steps=logs,initialNumber=B0,initialDustKg=B0*MD,parity=[float(v) for v in par],files=files)
def fixed():
 # Replay complete selected actual Q132 fixed-mixture archived face/stage.
 # No claim of rerun seasonal physics; this is a held-out recorded transaction.
 x=np.load(D/'Q-132/pericold-stage6.npz');a=x['pre_q'];qs=[a]
 for k in ('mix','fall','rad','ground'):qs.append(qs[-1]+x[k+'_dq'])
 qs.append(x['post_q']);n,g=initial(a,'uniform');B0=book(n,g)
 n1,g1,L=advance(n,g,qs,m,x['record'][0],x['mixMass'],x['fallMass'],x['ice_settled'],x['h_F']);L.update(mixMass=x['mixMass'],fallMass=x['fallMass'],settleMass=x['ice_settled'],F=x['h_F'])
 f=save('fixed-0.npz',dict(**L,n0=n,g0=g,n1=n1,g1=g1,record=x['record'],area=m.area,edges=np.column_stack((m.l,m.r))))
 return dict(name='fixed',source='Q-132/pericold-stage6.npz',mode='uniform',steps=[metrics(n1,g1,L,B0)],initialNumber=B0,initialDustKg=B0*MD,files=[f])
if __name__=='__main__':
 out=[]
 for args in [(2,'uniform','dry'),(5,'uniform','wet'),(5,'zero','zero'),(5,'donor','donor'),(8,'uniform','held')]:
  r=live(*args);out.append(r);print(r['name'],r['steps'],r['parity'],flush=True)
 out.append(fixed());print(out[-1]['steps'],flush=True)
 (P/'results.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),cases=out),indent=2,allow_nan=False)+'\n')
