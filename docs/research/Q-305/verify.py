"""Independent data and heat-ledger oracle. Does not import experiment or Q298."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
r=json.loads((P/'results.json').read_text());meas=json.loads((P.parent/'Q-298/measurements.json').read_text())
N=0;worst={};bdf={}
def check(name,x,tol):
 global N
 a=float(np.max(np.abs(x))) if np.size(x) else 0.
 assert a<=tol,(name,a,tol)
 worst[name]=max(worst.get(name,0.),a);N+=int(np.size(x))
def read(z):
 nr,nc=map(int,z['Tshape']);d=np.ascontiguousarray(z['Tpacked'].T).view('<u8').reshape(nr,nc);u=np.cumsum(np.cumsum(d,0,dtype=np.uint64),1,dtype=np.uint64);T=u.view('<f8');assert sha_bytes(T)==str(z['rawTSHA']);return T
def sha_bytes(T):return hashlib.sha256(T.tobytes()).hexdigest()
for a in r['cases']:
 parts=[];rr=[]
 for item in a['files']:
    f=P/item['path'];assert sha(f)==item['sha'];z=np.load(f);parts.append(read(z));rr.append(z['rows']);dz=z['dz']
 T=np.concatenate(parts);row=np.concatenate(rr);p=a['p'];rho=a['rho'];tm=a['tm'];L=a['latent'];mass=a['mass']
 cp=[v for v in meas['cp'] if v['rho']==rho];cp=sorted(cp,key=lambda x:x['T_K']);K=sorted([v for v in meas['conductivity']if v['rho']==rho],key=lambda x:np.mean(x['Tband']))
 c1=(cp[1]['cp_JkgK']-cp[0]['cp_JkgK'])/(cp[1]['T_K']-cp[0]['T_K']);c0=cp[0]['cp_JkgK']-c1*cp[0]['T_K']
 kt=[np.mean(v['Tband']) for v in K];kv=[next(u['value']for u in v['rows']if u['P_Pa']==p) for v in K];k1=(kv[1]-kv[0])/(kt[1]-kt[0]);k0=kv[0]-k1*kt[0]
 check('materialCp',a['material']['cpRef']-c0-c1*245,1e-10);check('materialK',a['material']['kRef']-k0-k1*245,1e-12)
 # Evaluate difference using midpoint identity, independent of stored primitive.
 dh=lambda v,w:rho*(v-w)*(c0+.5*c1*(v+w))
 q=lambda v,w,d:(v-w)*(k0+.5*k1*(v+w))/d
 check('meltPressure',611.657*(1-sum(av*math.expm1(bv*math.log(tm/273.16)) for av,bv in [(1195393.37,3),(80818.3159,25.75),(3338.26860,103.75)]))-p,1e-5)
 d=.5*(dz[:-1]+dz[1:]);dt=np.diff(row[:,0]);v=T[1:];w=T[:-1]
 flux=np.column_stack([np.zeros(len(v)),q(v[:,:-1],v[:,1:],d),q(v[:,-1],tm,dz[-1]/2)])
 de=dh(v,w)*dz;net=dt[:,None]*(flux[:,:-1]-flux[:,1:])
 check('nodes',de-net,2e-8);check('phaseStep',dt*flux[:,-1]-row[1:,2],1e-7)
 check('latentClosure',np.diff(row[:,1])-row[1:,2],2e-8)
 check('totalClosed',dh(T,T[0])@dz+row[:,1],1e-5)
 check('massLower',np.minimum(row[:,1],0),1e-6);check('massUpper',np.maximum(row[:,1]-mass*L,0),1e-6)
 check('Tmin',np.minimum(T-min(T[0].min(),tm),0),1e-10);check('Tmax',np.maximum(T-max(T[0].max(),tm),0),1e-10)
 check('upperEnergy',np.maximum(row[:,1]-np.maximum(dh(T[0],tm),0)@dz,0),1e-6)
 check('peak',row[:,1].max()/L-a['peakKg'],1e-12);check('final',row[-1,1]/L-a['endKg'],1e-12)
 s=lambda t:rho*(c0*np.log(t/245)+c1*(t-245));ds=(s(v)-s(w))@dz+row[1:,2]/tm
 check('entropyNonnegative',np.minimum(ds,0),1e-7)
 if a['stop']=='all_melt':check('phaseEventFull',row[-1,1]-mass*L,1e-6)
 if a['stop']=='all_ice':check('phaseEventZero',row[-1,1],1e-6)
 if a['name'] in ['1540-800-20-4-300-joint','1540-800-20-8-75-joint','1660-1000-20-4-300-joint']:
    def ode(t,y):
      yT=y[:-1];f=np.r_[0,q(yT[:-1],yT[1:],d),q(yT[-1],tm,dz[-1]/2)]
      return np.r_[(f[:-1]-f[1:])/(dz*rho*(c0+c1*yT)),f[-1]]
    ref=solve_ivp(ode,[0,row[-1,0]],np.r_[T[0],0.],method='BDF',rtol=2e-10,atol=2e-9,t_eval=row[:,0]);assert ref.success
    bdf[a['name']]=dict(maxT=float(np.max(abs(ref.y[:-1].T-T))),maxKg=float(np.max(abs(ref.y[-1]-row[:,1]))/L),endKg=float((ref.y[-1,-1]-row[-1,1])/L),peakKg=float(ref.y[-1].max()/L))
for a in r['archiveBounds']:
 f=P.parent/'Q-298'/a['path'];assert sha(f)==a['sha'];z=np.load(f);T=read(z);check('archiveFinalT',T[-1].max()-a['finalMax'],1e-12)
for k,v in r['inputPins'].items():assert sha(P.parent/k)==v
(P/'verification.json').write_text(json.dumps(dict(checks=N,worst=worst,bdf=bdf),indent=2))
print(N,worst,bdf)
