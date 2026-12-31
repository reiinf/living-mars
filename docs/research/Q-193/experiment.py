from model import *
import hashlib,json,io,zipfile,os
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
prior=json.loads((D/'Q-181/results.json').read_text());q133=json.loads((D/'Q-133/results.json').read_text());m=B.q109.m;W=m.area.astype(np.longdouble)
def dg(arr):return hashlib.sha256(b''.join(np.asarray(a,dtype='<f8').tobytes() for a in arr)).hexdigest()
def save(name,vals):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(vals.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<=800000,(name,f.stat().st_size)
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f))
def book(a,z,opts):
 q,C,s,N,Ng,V,vl,I,Sl=a;mass=q[:,:,0].astype(np.longdouble);u=q[:,:,1:4].astype(np.longdouble)/mass[:,:,None];e=q[:,:,4].astype(np.longdouble).sum(1)+G*z*mass.sum(1)+s[:,1]+s[:,2]+G*z*s[:,0]
 om=opts['omega'];r=m.radius;xy=np.sum(m.xyz[:,:2]**2,axis=1).astype(np.longdouble);rot=om*r*r*xy
 ax=r*(m.xyz[:,0,None]*q[:,:,2]-m.xyz[:,1,None]*q[:,:,1]).astype(np.longdouble).sum(1)+rot*(mass.sum(1)+s[:,0])+s[:,3]
 return np.r_[W@C.sum(1).astype(np.longdouble),W@(V.sum(1,dtype=np.longdouble)+vl.sum(1,dtype=np.longdouble)+I.sum(1,dtype=np.longdouble)+s[:,0]+Sl),W@e,W@ax,W@(N.sum((1,2),dtype=np.longdouble)+Ng)]
def read(source):
 f=D/'Q-181'/f'{source}-last.npz';x=np.load(f);keys=('q','C','s','N','Ng','V','vl','I','Sl');a=tuple(x[k].copy()for k in keys);z,Rs,cp=[x[k].copy()for k in ('z','Rs','Cps')]
 opts=dict(q133['cases'][5],Rs=Rs,Cps=cp,alpha=1.);base=next(a0 for a0 in prior['cases'] if a0['name']==source);assert dg(a)==base['physicalDigest'][-1]
 return f,a,z,opts,base['physicalDigest'][-1]
def run(name,source,mode,dt,inner,method='event',audit=None):
 f,a,z,opts,digest=read(source);rec=A.q83.forcing(1000.,dt,opts['age'])[int(800/dt):];B0=book(a,z,opts);TOA=terrain=0;stats=[];physical=[];last=None
 for j,r in enumerate(rec):
  pre=snap(*a);a,L=step(*a[:8],z,m,r,opts,mode,a[8],inner=inner,method=method)
  if audit:audit(pre,a,L,r,z,opts,inner)
  q,C,s,N,Ng,V,vl,I,Sl=a;H=L['heat'];TOA+=W@(H['ASR']-H['OLR']);terrain+=np.sum(r[0]*L['face']['St'],dtype=np.longdouble)
  b1=book(a,z,opts);delta=b1-B0;delta[-3]-=TOA;delta[-2]-=terrain;den=np.maximum(abs(B0),1);den[-2]=max(1,B0[:6].sum()*m.radius*400);err=np.asarray(abs(delta)/den,float);assert np.max(err)<2e-11
  halves=[sub[k] for sub in L['subs'] for k in ('L1','L2')];en=L['end'];ev=np.concatenate([sub['events'] for sub in L['subs']])
  st=dict(step=j,elapsed=800+(j+1)*dt,fallKg=float(sum(W@h['fall'] for h in halves)),settleKg=float(sum(W@h['ground']['ice_settled'] for h in halves)),evaporatedKg=float(sum(W@h['ground']['evaporated'] for h in halves)),depositedKg=float(sum(W@h['ground']['deposited'] for h in halves)),globalIce=float(W@I.sum(1)),globalVapor=float(W@(V.sum(1)+vl.sum(1))),globalGround=float(W@(s[:,0]+Sl)),groundN=float(W@Ng),radiusMax=float(en['radius'].max()),Tmin=float(en['T'].min()),Tmax=float(en['T'].max()),maxRe=float(en['Re'].max()),extensionRows=int(en['extension'].sum()),PbMin=float(en['pressure'][:,0].min()),PbMax=float(en['pressure'][:,0].max()),PiMin=float(en['pressure'][:,1].min()),PiMax=float(en['pressure'][:,1].max()),mantleComplete=int(np.sum(ev[:,10]>0)),residual=err.tolist(),ASR=float(W@H['ASR']),OLR=float(W@H['OLR']))
  stats.append(st);physical.append(dg(a));print(name,st,flush=True)
  last=L
 files=[save(name+'-last.npz',dict(zip(('q','C','s','N','Ng','V','vl','I','Sl'),a),z=z,Rs=opts['Rs'],Cps=opts['Cps'],area=m.area,record=rec[-1]))]
 files.append(save(name+'-opt.npz',last['heat']))
 return dict(name=name,source=source,mode=mode,dt=dt,inner=inner,method=method,sourceFile=str(f.relative_to(D)),sourceSHA=sha(f),openingDigest=digest,acceptedSteps=len(rec),records=rec,stats=stats,physicalDigest=physical,files=files,continuationTOA=float(TOA),continuationTerrain=float(terrain))
cases=[('cloud100h25','cloud','cloud',100.,25.),('cloud50h25','cloud','cloud',50.,25.),('cloud25h25','cloud','cloud',25.,25.),('cloud100h50','cloud','cloud',100.,50.),('clear100h25','clear','clear',100.,25.),('clear50h25','clear','clear',50.,25.)]
if __name__=='__main__':
 sel=os.environ.get('Q193_CASES');out=[]
 for spec in cases:
  if sel and spec[0] not in sel.split(','):continue
  out.append(run(*spec));(P/(os.environ.get('Q193_RESULTS','results.json'))).write_text(json.dumps(dict(cases=out,modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
