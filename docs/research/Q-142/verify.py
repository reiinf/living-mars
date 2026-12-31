"""Independent raw arrays, actual Q130/Q136 source, finite conservation and transfer checks."""
from pathlib import Path
import numpy as np,json,hashlib,sys,gzip
P=Path(__file__).resolve().parent;D=P.parent;M=json.loads((P/'manifest.json').read_text());N=json.loads((P/'node-results.json').read_text());count=0;worst={};exact={}
def ck(b,k):
 global count
 assert b,k;count+=1
def err(a,b,absTol,relTol,label):
 global count
 a,b=np.asarray(a),np.asarray(b);ck(a.shape==b.shape,label+' shape');ck(np.all(np.isfinite(a)) and np.all(np.isfinite(b)),label+' finite');e=abs(a-b);tol=absTol+relTol*abs(b);ck(np.all(e<=tol),(label,float(e.max(initial=0)),float(np.max(e/(np.maximum(tol,1e-300))))));count+=a.size;worst[label]=max(worst.get(label,0.),float(e.max(initial=0)));exact[label]=exact.get(label,0)+int(np.count_nonzero(a==b))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def raw(a):
 p=P/a.get('pack',a['file']);b=p.read_bytes()
 if a.get('pack'):
  if a['pack'].endswith('.gz'):b=gzip.decompress(b)
  b=b[a['offset']:a['offset']+a['bytes']]
 ck(len(b)==a['bytes'] and hashlib.sha256(b).hexdigest()==a['sha256'],'frozen bytes');return b
def load(a):return np.frombuffer(raw(a),dtype='<f8').reshape(a['shape'])
R={x['name']:x for x in json.loads((P/'worker-packs.json').read_text())}
for v in M['packs']+[x['pack']for x in R.values()]:
 p=P/v['file'];ck(p.stat().st_size==v['bytes']<800000 and sha(p)==v['sha256'],'compressed pack hash')
def jsload(name,k,shape):
 a=next(x for x in R[name]['arrays']if x['file']==name+'-'+k+'.bin');return np.frombuffer(raw(a),dtype='<f8').reshape(shape)
for f,h in M['sources'].items():ck(sha(D/f)==h,'immutable prior source')
sys.path.insert(0,str(D/'Q-136'));import accelerated as a
q=a.q130.q89;tables=dict(K=q.K,FT=q.FT,TT=q.TT,PP=q.PP,idx=q.idx,weight=q.weight,OUT=a.q130.base.q119.OUT,OP=a.q130.OP)
for k,v in tables.items():err(load(M['table'][k]),v,0,0,'native table '+k)
C=M['constants'];nG=232;nF=239
def q136ref(f,tau):
 n=len(tau);get=lambda k,shape:f[k] if k in f else np.zeros(shape);return np.column_stack((f['ASR'],f['OLR'],f['surfaceHeat'],f['layerHeat'],f['deepHeat'],get('cloudReflection',n),get('cloudSW',(n,2)),get('cloudLWDelta',(n,3)),get('cloudSWDelta',(n,3)),tau,f['spectralPressure']))
for c,nr in zip(M['cases'],N['cases']):
 name=c['name'];ck(name==nr['name'],'case identity');x=load(c['input']);ref=load(c['output']);y=jsload(name,'js',ref.shape);n=len(x);dt=x[0,15];scale=dt if c['kind']=='q136'else 1
 v=x[:,:8].reshape(n,2,4);sig,W,V,L=np.moveaxis(v,-1,0);dry=sig-W;I=W-V-L;T=x[:,8:10];Ts=x[:,10];Td=x[:,11];S=x[:,12];mu=x[:,13];alb=x[:,14]
 tau=C['K0']*2.5*np.maximum(I,0);err(y[:,15:17],tau,2e-10,2e-12,'independent optical depth');ck(np.all(dry>0)&np.all(W/dry<=.01)&np.all(I>=-1e-12)&np.all(L<=1e-12),'finite trace water');ck(np.all((T>=q.TT[0])&(T<=q.TT[-1])),'optical temperature interval')
 # Re-derive native pressure: actual Q130 mixed dry broadening vs Q95 clear dry branch.
 Pi=C['g']*sig[:,1];Pb=C['g']*sig.sum(1);mid=np.column_stack(((Pb+Pi)/2,Pi/2))/100;xc=C['XC']*C['R']*dry/(C['R']*dry+C['Rv']*V)
 if c['kind']=='q136':xc[~np.any(W>0,axis=1)]=C['XC_dry']
 pressure=mid*(xc+(1-xc)*.75)/(.95+.05*.75);err(y[:,17:19],pressure,2e-10,2e-12,'independent spectral midpoint')
 err(y,ref,scale*2e-10,2e-12,'flux '+c['kind']);err((y[:,2:6].sum(1)-y[:,0]+y[:,1])/scale,np.zeros(n),1e-8,0,'independent TOA energy budget W m-2')
 ck(np.all(y[:,0]>=-1e-8)&np.all(y[:,1]>=-1e-8)&np.all(y[:,6:9]>=-1e-7),'finite nonnegative optical flux')
 if c['kind']=='q130':
  with np.load(D/'Q-130'/(name+'.npz'))as f:
   prior=np.column_stack((f['ASR'],f['OLR'],f['surfaceHeat'],f['layerHeat'],f['deepHeat'],f['reflection'],f['cloudSW'],f['groundLW'],f['airLW'],f['groundSW'],f['airSW'],f['tau']))
   err(ref[:,:17],prior,0,0,'original Q130 frozen field');err(x[:,8:10],f['T'],0,0,'original Q130 frozen T');err(x[:,12:15],np.column_stack((f['S'],f['mu'],f['alb'])),0,0,'original Q130 boundary')
   d=load(c['diagnostic']);js=jsload(name,'jsdiag',d.shape);ids=f['sample'].astype(int);cols=[ids,*[f['lw'+k].reshape(len(ids),-1)for k in ('gt','ce','cs','R','Tr','Em','U','D','B')],*[f['sw'+k].reshape(len(ids),-1)for k in ('direct','U','D','coeff')]];err(d,np.column_stack(cols),0,0,'original Q130 native groups');err(js,d,2e-10,2e-12,'portable native spectral groups')
   vals=js[:,1:1+21*nF];r,tr,em=(vals[:,k*2*nF:(k+1)*2*nF].reshape(len(ids),2,nF)for k in (3,4,5));err(r+tr+em,np.ones_like(r),3e-13,0,'independent spectral passivity');ck(np.min(vals)>=-1e-10,'nonnegative group packets')
   B=vals[:,18*nF:21*nF].reshape(len(ids),3,nF);planck=C['SIG']*x[ids][:,[10,8,9]]**4;err(B.sum(2),planck,2e-10,2e-12,'Planck flux sum')
   U=vals[:,12*nF:15*nF].reshape(len(ids),3,nF);Dn=vals[:,15*nF:18*nF].reshape(len(ids),3,nF)
   flux=np.column_stack(((Dn[:,0]-U[:,0]).sum(1),(U[:,0]+Dn[:,1]-U[:,1]-Dn[:,0]).sum(1),(U[:,1]+Dn[:,2]-U[:,2]-Dn[:,1]).sum(1),U[:,2].sum(1)))
   err(flux,y[ids][:,[9,10,11,1]],2e-10,2e-12,'independent LW group flux')
   err(y[:,12]/.92+y[:,7:9].sum(1)+y[:,6],S,1e-8,0,'independent SW budget')
   err(y[:,9:12].sum(1)+y[:,1],np.zeros(n),1e-9,0,'independent LW budget')
 else:
  with np.load(D/'Q-136'/(name+'.npz'))as f:
   err(ref,q136ref(f,tau),2e-8,2e-13,'original Q136 frozen ledger');err(x[:,12]*dt,f['incident'],2e-8,2e-13,'actual Q136 forcing')
   err(np.asarray([dt]),np.asarray([f['record'][0]]),0,0,'actual Q136 interval')
   if 'cloudTau'in f:err(tau,f['cloudTau'],2e-10,2e-12,'actual Q136 cloud optical depth')
   if not c['flags'][0]:err(y[:,6:15],np.zeros((n,9)),0,0,'clear no cloud response')
  ck(max(c['replayResidual'].values())<1e-8,'native actual heat replay')
 ck(nr['chunkExact'] and nr['parity']['count']==y.size,'bounded chunk bitwise');ck(len(nr['timing'])==3 and len(c['timing']['repeats'])==3,'paired three timings');
 for tim in nr['timing']:ck(tim['bytesIn']==x.nbytes and tim['bytesOut']==y.nbytes+(js.nbytes if c['kind']=='q130'else 0) and tim['threadCPUms']>0 and tim['wallMs']>=0,'transfer size and timing')
 ck(nr['workerMemory']['sampledPeak']['arrayBuffers']>=nr['workerMemory']['before']['arrayBuffers'],'sampled memory')
 ck(nr['parity']['maxAbs']<=worst['flux '+c['kind']]+1e-15,'worker report consistency')
ck(len(N['guards'])==10 and all(g['atomic'] for g in N['guards']) and N['recovery'],'atomic reject/retry');ck(N['tableBytes']==sum(x['bytes']for x in M['table'].values()),'table transfer');
report=dict(checks=count,maxAbsolute=worst,equal=exact,scenarios=len(M['cases']),scope='Actual optical sources only, no dynamics',browser=json.loads((P/'browser-results.json').read_text())['status'])
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(count,worst)
