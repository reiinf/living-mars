"""Generate private ephemeral actual fallback inputs + native exact reference.
Only derived broadband references and metadata published; no raw n/k values.
"""
from pathlib import Path
import numpy as np,json,hashlib,time,sys,math,gzip
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-178'));import accelerator as A
O=A.O;X=A.X;E=A.E
TMP=Path('/tmp/q190-direct');TMP.mkdir(exist_ok=True)
manifest=json.load(open(D/'Q-184/manifest.json'))
c=next(c for c in manifest['cases']if c['name']=='actual1828');r=next(r for r in c['refs']if r['method']=='q178'and r['mode']=='hybrid')
def read(f):
 b=(D/'Q-184'/f['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==f['sha256'];b=gzip.decompress(b)if f.get('gzip')else b;return np.frombuffer(b,dtype='<f8')
rows=read(c['input']).reshape(-1,6);dec=read(r)[:2*len(rows)].reshape(-1,2);idx=np.flatnonzero(dec[:,1]==0);assert len(idx)==84
q174=np.load(D/'Q-174/exact-queries-00.npz');assert rows.tobytes()==q174['coords'][:,:6].tobytes()
# Deterministic varied actual rows for rapid sample checkpoint, then all others.
order=list(dict.fromkeys([int(idx[np.argmax(rows[idx,2])]),int(idx[np.argmin(rows[idx,2])]),int(idx[np.argmax(rows[idx,3])]),int(idx[np.argmin(rows[idx,1])]),int(idx[np.argmax(rows[idx,1])]),*map(int,idx[np.argsort(rows[idx,2])][np.linspace(0,len(idx)-1,7,dtype=int)])]))
if '--sample' not in sys.argv:order+=list(map(int,np.setdiff1d(idx,order)))
report=dict(scope='Actual Q174 exact opening 1828 rows and Q184/Q178 hybrid 84 fallback IDs. Private x,n,k,weights generated in /tmp only. Native direct broadband reference matches archived Q174 exact moment hash.',requested=len(order),sampleIds=order[:8],rows=[],sourceSHA=hashlib.sha256((D/'Q-174/exact-queries-00.npz').read_bytes()).hexdigest(),cache=A.old.CACHE,toolchain=dict(clang=False,emcc=False,wasmLd=False,native='g++ original Q144/Q167 bridges'))
def prep(T,r):
 if r<=100:
  sw,swW=X.solar_grid(r,1);bl=X.fixed(1);return [(sw,swW),*[(lam,wt if j!=len(bl)-1 else wt*O.planck_nu(nu,T))for j,(lam,wt,nu)in enumerate(bl)]]
 lam,wt=E.intervals(.1,5.,O.W,r,1,True);blocks=[(lam,wt*O.planck_lam(lam,O.SOLT))]
 for lo,hi in (*O.BN,(2000,1e5)):
  L=max(lo,10000/O.W[-1]);knots=10000/O.W
  if (lo,hi)==(2000,1e5):
   e=np.r_[L,np.sort(knots[(knots>L)&(knots<hi)]),hi];nu,w=O.gauss_intervals(e,2);w*=O.planck_nu(nu,T)
  else:nu,w=E.intervals(L,hi,knots,r,1)
  blocks.append((10000/nu,w))
 return blocks
for i in order:
 file=TMP/f'{i}.bin';ref=TMP/f'{i}-points.bin';meta=TMP/f'{i}.json'
 if meta.exists():
  row=json.load(open(meta));report['rows'].append(row);continue
 _,T,r,area,j,k=rows[i];ct=time.process_time();wt=time.perf_counter();blocks=prep(T,r);offsets=np.r_[0,np.cumsum([len(x[0])for x in blocks])];lam=np.concatenate([x[0]for x in blocks]);w=np.concatenate([x[1]for x in blocks]);x=np.ascontiguousarray(2*np.pi*r/lam);n,ka=O.ri(T,lam,'compiled');n=np.ascontiguousarray(n);ka=np.ascontiguousarray(ka);prepCPU=time.process_time()-ct;prepWall=time.perf_counter()-wt
 ct=time.process_time();wt=time.perf_counter();o=np.empty((len(x),3));status=O.lib().q144_mie(len(x),x,n,ka,o)if r<=100 else E.lib().q167_mie(len(x),x,n,ka,o,1);nativeCPU=time.process_time()-ct;nativeWall=time.perf_counter()-wt;assert status==0
 ex,ab,g=o.T;sc=ex-ab;M=np.column_stack((ex,sc,sc*g));mom=np.array([w[a:b]@M[a:b]/w[a:b].sum()for a,b in zip(offsets[:-1],offsets[1:])]);assert A.old.passive(mom)
 h=hashlib.sha256(mom.astype('<f8').tobytes()).hexdigest();target=q174['momenthash'][i].decode();assert h==target,(i,r,h,target)
 packet=np.r_[offsets,x,n,ka,w].astype('<f8');file.write_bytes(packet.tobytes());ref.write_bytes(M.astype('<f8').tobytes());(TMP/f'{i}-mom.bin').write_bytes(mom.astype('<f8').tobytes())
 row=dict(id=i,column=int(rows[i,0]),T=float(T),r=float(r),area=float(area),layer=int(j),cohort=int(k),fine=int(r>100),nodes=len(x),maxX=float(x.max()),minX=float(x.min()),nativeCPU=nativeCPU,nativeWall=nativeWall,prepCPU=prepCPU,prepWall=prepWall,inputSHA=hashlib.sha256(file.read_bytes()).hexdigest(),momentSHA=h,archivedHashMatch=True)
 meta.write_text(json.dumps(row,indent=2)+'\n');report['rows'].append(row);print(i,r,len(x),nativeCPU,flush=True)
 (P/'native-results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
# Save derived moments only, no raw RI/input arrays.
np.savez_compressed(P/'native-moments.npz',id=np.array([r['id']for r in report['rows']]),mom=np.array([np.fromfile(TMP/f"{r['id']}-mom.bin",dtype='<f8').reshape(37,3)for r in report['rows']]))
report['complete']=len(report['rows'])==84;report['totalNativeCPU']=sum(r['nativeCPU']for r in report['rows']);report['totalPrepCPU']=sum(r['prepCPU']for r in report['rows']);(P/'native-results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
