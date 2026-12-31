"""Finite conditional vented pore retention after actual Q134 contact/settling
and before actual Q80/Q58 surface routing. Uses native original Q26 JS.
Pore volume is a hypothesis; opening water/heat strictly from actual Q149."""
from pathlib import Path
import sys,importlib.util,math,hashlib,subprocess,json
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q149=load('q152_q149','Q-149/model.py');q134=q149.q134;q140=q149.q140;q122=q149.q122;q116=q149.q116;base=q149.base;q114=q149.q114;atm=q149.atm;G,CS,CD,OMEGA=q149.G,q149.CS,q149.CD,q149.OMEGA;q80=q122.q86.q80
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
class Native:
 def __init__(self):self.proc=subprocess.Popen(['node',str(P/'native.mjs')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
 def run(self,inputs):
  self.proc.stdin.write(json.dumps(inputs,allow_nan=False)+'\n');self.proc.stdin.flush();res=json.loads(self.proc.stdout.readline())
  if not res['ok']:raise ValueError(res['error'])
  return res['out']
 def close(self):self.proc.stdin.close();self.proc.wait(timeout=5)

def load_open(source,case='held',site='hellas',active=True,warm=True):
 # Actual immutable previous Q149 opening, not a reconstruction as new source.
 x=q149.opening(case,site,active,warm);old=np.load(D/'Q-149'/f'{source}-opening.npz')
 for k,n in [('q','q0'),('s','s0'),('T','T0'),('I','I0'),('L','L0'),('C','C'),('bank','bank'),('bank0','bank0')]:
  if not np.array_equal(x[k],old[n]):raise ArithmeticError(('opening archive mismatch',k))
 x['sourceSha']=sha(D/'Q-149'/f'{source}-opening.npz');x['source']=source;return x

def trap(native,T,I,L,C,A,z,rf2,pore,front,poreH,tag,poreTag,pressure,k,Pc,mode,dt,fraction=.2):
 if mode not in ('off','open','sealed') or k<0 or Pc<0 or not 0<fraction<=1:raise ValueError('pore scenario')
 Ac=A*fraction;cap=Ac*.25*.1*1000.;W=I+L;inputs=[]
 for i in np.ndindex(A.shape):inputs.append(dict(T=float(T[i]),area=float(Ac[i]),pond=float(A[i]),water=float(L[i]),pore=float(pore[i]),pressure=float(pressure),k=k,Pc=Pc,dt=dt,mode=mode))
 out=native.run(inputs);shape=A.shape
 reshape=lambda key:np.array([r[key]for r in out],float).reshape(shape)
 dm=reshape('dm');pn=reshape('pore');fn=reshape('front');static=reshape('staticLimitKg')
 if np.any(dm<0) or np.any(dm>L+1e-8) or np.any(pn>cap+1e-7) or abs(float((pn-pore-dm).sum()))>1e-7 or np.max(abs(pn-Ac*.25*1000*fn))>1e-7:raise ArithmeticError('finite Q26 pore geometry/stock')
 Tn=T.copy();In=I.copy();Ln=L.copy();tn=tag.copy();pT=poreTag.copy();pH=poreH.copy();E0=q122.solidH(T,I,L,C,A);dH=np.zeros_like(A);hydro=np.zeros_like(A);dD=np.zeros_like(A);dPS=np.zeros_like(A);dPC=np.zeros_like(A);dPE=np.zeros_like(A);de=np.zeros_like(A);dj=np.zeros_like(A);dtag=np.zeros_like(A)
 for i in np.ndindex(A.shape):
  if dm[i]==0.:continue
  # Only mobile liquid, source h_l. Existing retained material is separate;
  # no new thermal store is allocated. Warm pore water is a thermally
  # isolated increment: not a prediction of freezing or release.
  oldL=float(L[i]);nl=oldL-dm[i];E=E0[i]
  dH[i]=dm[i]*float(np.interp(T[i],q80.q51.TLIQ,q80.q51.HLIQ))
  hydro[i]=q80.hydro(oldL,A[i],G)-q80.hydro(nl,A[i],G)
  Tn[i],Ln[i],_,_,_=q80.phase(float(W[i]-dm[i]),float(E-dH[i]-hydro[i]),float(C[i]),float(A[i]),G);In[i]=W[i]-dm[i]-Ln[i]
  # Retained water uniform over the declared advancing connected depth;
  # absolute PE and signed capillary free-energy proxy counted once.
  dPS[i]=.5*G*(pn[i]*fn[i]-pore[i]*front[i])
  dPC[i]=Pc*dm[i]/1000.
  dPE[i]=G*z[i]*dm[i]-dPS[i]
  dD[i]=hydro[i]+dPS[i]+dPC[i]
  de[i]=dH[i]+dPE[i]-dPC[i]+dD[i]
  dj[i]=OMEGA*rf2[i]*dm[i]
  pH[i]+=dH[i]
  dtag[i]=dm[i]*tag[i]/W[i];tn[i]-=dtag[i];pT[i]+=dtag[i]
 if np.any(dD< -1e-9) or np.any(tn< -1e-8) or np.any(pT>pn+1e-8):raise ArithmeticError('pore energy/tag')
 E1=q122.solidH(Tn,In,Ln,C,A);res=(E1-E0)-G*z*dm+de
 if np.max(abs(res))>2. or abs(float((In+Ln+pn-I-L-pore).sum()))>1e-6:raise ArithmeticError(('local trap ledger',float(np.max(abs(res)))))
 details=dict(poreBefore=pore,frontBefore=front,poreHBefore=poreH,poreTagBefore=poreTag,poreAfter=pn,frontAfter=fn,poreHAfter=pH,poreTagAfter=pT,dm=dm,tagBefore=tag,tagAfter=tn,dtag=dtag,dH=dH,hydro=hydro,dPS=dPS,dPC=dPC,dPE=dPE,dD=dD,de=de,dj=dj,res=res,T0=T,I0=I,L0=L,T1=Tn,I1=In,L1=Ln,staticLimit=static)
 meta=dict(mode=mode,k=k,Pc=Pc,pressure=pressure,dt=dt,fraction=fraction,inputs=inputs,outputs=out,trapKg=float(dm.sum()),trappedWaterKg=float(pn.sum()),staticLimitKg=float(static.sum()),dissJ=float(dD.sum()),energyIncrementJ=float(de.sum(dtype=np.longdouble)),JIncrement=float(dj.sum(dtype=np.longdouble)),maxCellEnergyResidualJ=float(np.max(abs(res))),taggedTrapKg=float(dtag.sum()))
 return Tn,In,Ln,tn,pn,fn,pH,pT,meta,details

def step(native,x,q,s,T,I,L,tag,pore,front,poreH,poreTag,e,jg,k,Pc,mode,dt,fraction=.2):
 qn,sn,Tn,In,Ln,e,jg,r,ar=q134.step(q,s,T,I,L,x,dt,True,True,1000.,3e-7,3e-6,OMEGA,e,jg,True,True,True)
 dm=ar['contact_dm'];W=I+L;te=np.maximum(dm,0.)*np.divide(tag,W,out=np.zeros_like(tag),where=W>0);tn=tag-te+ar['fine_fineDepositKg']
 fp=x['fp'];j=fp['parent'];A=fp['A'];rf2=x['m'].radius**2*np.sum(q122.fineXYZ(fp)[...,:2]**2,axis=-1);_,geom=atm.geometry(qn,x['z']);pressure=float(geom['Pb'][j])
 Tn,In,Ln,tn,pn,fn,pH,pT,meta,detail=trap(native,Tn,In,Ln,x['C'],A,fp['z'],rf2,pore,front,poreH,tn,poreTag,pressure,k,Pc,mode,dt,fraction)
 e+=meta['energyIncrementJ'];jg+=meta['JIncrement']
 rr,info=q140.route(fp,Tn,In,Ln,x['C'],tn,dt,1,OMEGA,True);Tn,In,Ln,tagfinal=[rr[a]for a in('T1','I1','L1','tag1')]
 e+=info['faceDissJ'];jg+=info['groundAngularRemap']
 # Retain exact local and parent-row snapshots each step, global q/s only on
 # sampled boundaries; all full state hashes in JSON.
 keep=dict(contact_dm=dm,fall=ar['fine_fineDepositKg'],contact_I0=ar['contact_groundI0'],contact_L0=ar['contact_groundL0'],contact_T0=ar['contact_groundT0'],tag0=tag,tagEvap=te,TBeforePore=ar['T1'],IBeforePore=ar['I1'],LBeforePore=ar['L1'],parentQBefore=q[j],parentQAfter=qn[j],parentSBefore=s[j],parentSAfter=sn[j],parentTerrain=np.array(ar['terrain']),**{'pore_'+k:v for k,v in detail.items()},**{'route_'+k:v for k,v in rr.items()})
 return qn,sn,Tn,In,Ln,tagfinal,pn,fn,pH,pT,e,jg,r,meta,info,keep
