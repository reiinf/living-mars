"""Joint implicit native thermal solve: finite source + all receiving dry
cells + real finite surface enthalpy. No altered Q202 temperatures/material,
no added energy or boundary forcing. Q182 phase and Q132 optics retained."""
from pathlib import Path
import sys,importlib.util,inspect,numpy as np,math,hashlib
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q290_q282',D/'Q-282/model.py');b=importlib.util.module_from_spec(spec);sys.modules[spec.name]=b;spec.loader.exec_module(b)
e=b.e;m=b.m;q=b.q;q182=b.q182;q164=q182.q164;p=b.p;g=e.g;G=b.G;SOL=b.SOL;KEYS=b.KEYS
MODE='mineral'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()

def thermal(H,W,td,C,K,Tsrc,src,dt):
    """One undirected conservative thermal network, simultaneous BE, fixed
    inherited conductivity, actual Q202 dry sensible h and Q45 latent surface.
    Dry trial guesses may exceed guard only to identify rejection; no such
    solution accepted or supplied to radiation, pore or atmospheric model."""
    td=np.asarray(td,float);C=np.asarray(C,float);Tsrc=np.asarray(Tsrc,float);n=len(C);ns=len(Tsrc);c=np.r_[C,src['cap']];old=np.r_[td,Tsrc];guess=old.copy()
    m.drycheck(td);assert len(K)==n and len(td)==n and len(src['cap'])==ns
    edges=[(j,j+1,K[j+1])for j in range(n-1)]
    if ns:
      idx=int(src['index']);assert 0<=idx<n
      edges.append((idx,n,src['connect']));edges.extend((j,j+1,src['internal'])for j in range(n,n+ns-1))
    edges=np.asarray(edges,float).reshape((-1,3));aidx=edges[:,0].astype(int);bidx=edges[:,1].astype(int);ks=edges[:,2]
    if np.any(~np.isfinite(c))or np.any(c<=0)or np.any(K<=0)or np.any(ks<0)or dt<=0:raise ValueError('finite thermal geometry')
    for i in range(80):
      ce=c.copy();ce[:n]*=m.secs(td,guess[:n],MODE);M=np.diag(ce/dt)
      for j,k,h in zip(aidx,bidx,ks):M[j,j]+=h;M[k,k]+=h;M[j,k]-=h;M[k,j]-=h
      M[0,0]+=K[0];r=ce*old/dt;v=np.zeros(len(c));v[0]=K[0]
      a=np.linalg.solve(M,r);bs=np.linalg.solve(M,v)
      def obj(ts,kind):return q164.CS*ts+W*g.hs(ts,kind,p)+dt*K[0]*((1-bs[0])*ts-a[0])
      hmi=obj(g.Tm,'ice');hml=obj(g.Tm,'liquid')
      if H<hmi:
       if H<obj(g.Tlo,'ice'):raise ValueError('TES surface below Q45 phase domain')
       ts=brentq(lambda t:obj(t,'ice')-H,g.Tlo,g.Tm,xtol=1e-10)
      elif H>hml:
       if H>obj(g.Thi,'liquid'):raise ValueError('TES surface above Q45 phase domain')
       ts=brentq(lambda t:obj(t,'liquid')-H,g.Tm,g.Thi,xtol=1e-10)
      else:ts=g.Tm
      t=a+bs*ts
      if max(abs(t-guess))<1e-11:break
      guess=t
    else:raise ArithmeticError('simultaneous source+substrate nonlinear convergence')
    try:m.drycheck(t[:n])
    except ValueError as err:
      # Rejected trial only: expose independent oracle inputs, not a state.
      err.probe=dict(H=H,W=W,ts=float(ts),oldDry=td.tolist(),oldSource=Tsrc.tolist(),trialDry=t[:n].tolist(),trialSource=t[n:].tolist(),C=C.tolist(),K=np.asarray(K).tolist(),cap=np.asarray(src['cap']).tolist(),contact=src['connect'],internal=src['internal'],index=int(src['index']),dt=float(dt));raise
    assert np.all(t[n:]>0)
    en=c*(t-old);en[:n]=C*(m.h(t[:n],MODE)-m.h(td,MODE));expected=np.zeros_like(t);F0=dt*K[0]*(ts-t[0]);ef=dt*ks*(t[bidx]-t[aidx]);np.add.at(expected,aidx,ef);np.add.at(expected,bidx,-ef);expected[0]+=F0
    resid=en-expected;Hn=H-F0;total=float((Hn-H)+en.sum());err=float(max(abs(resid)))
    if abs(total)>2e-5 or err>2e-5:raise ArithmeticError(('joint source+all dry face ledger',total,err))
    Fsoil=np.r_[F0,-ef[:n-1]];Fsource=ef[n-1:];Eout=float(Fsource[0]) if ns else 0.
    if abs(Eout+en[n:].sum())>2e-5:raise ArithmeticError('finite source debit')
    return dict(H=Hn,TD=t[:n],Tsrc=t[n:],surfaceT=ts,soilFlux=Fsoil,sourceFlux=Fsource,sourceDelivery=Eout,residual=total,maxNodeResidual=err,iterations=i+1,netNodeDelta=en,expectedNodeDelta=expected)

# Clone exact native Q182 pore step with *only* its energy ledger accepting
# the amount delivered by a separately conserved finite source, never TOA.
raw=inspect.getsource(q182.step);needle="diff[2]-=np.longdouble(st['toa']/x['m'].area[0])";assert raw.count(needle)==1
clone=raw.replace(needle,needle+";diff[2]-=np.longdouble(st['sourceDelivery'])").replace('def step(','def finite_source_step(',1)
ns=dict(q182.__dict__);exec(compile(clone,'<Q182 native with source debit only>','exec'),ns);pore_step=ns['finite_source_step']

def groundstep(Tsrc,src,hold):
  # Actual Q164 sequence. Native operators and declarations Q132/Q182/Q45
  # unchanged. Moving source and all five/more soil cells together changes
  # only conductive transfer, not geometry or heat of the atmosphere.
  def step(Q,S,TD,x,record,radiation=True):
    dt=record[0];mesh=x['m'];z=x['z'];K=x['K'];C=x['Cdeep'];before=q164.book_local(Q,S,z,mesh);assert mesh.n==1 and x['mode']!='legacy'
    qm,lm,fm=q164.coupled.vertical_mix(Q,z,mesh,dt,1000.,q164.OMEGA,p);qf,lf,ff=q164.coupled.vertical_fall(qm,z,mesh,dt,3e-6,q164.OMEGA,True,p)
    qr,sr,led,fr=q164.batch.BATCH(qf,S,z,mesh,record,q164.OMEGA,radiation,p)
    ext=fr['surfaceHeat']+fr['conductive'];sn=S.copy()
    t=thermal(float(S[0,1]+ext[0]),float(S[0,0]),TD[0],C,K[0],Tsrc,src,dt)
    sn[0,1]=t['H'];tdn=t['TD'][None,:].copy();sn[:,2]=m.h(tdn,MODE)@C
    qn,sg,lg,fg=q164.coupled.ground_exchange(qr,sn,z,mesh,dt,3e-7,3e-6,True,q164.OMEGA,p)
    if not np.array_equal(sg[:,2],sn[:,2]):raise ArithmeticError('native ground exchange double deep debit')
    TS,_,L=g.surface_decode(sg,p,q164.CS,q164.CD);after=q164.book_local(qn,sg,z,mesh)
    toa=np.sum(mesh.area.astype(np.longdouble)*(fr['ASR']-fr['OLR']).astype(np.longdouble),dtype=np.longdouble)
    diff=after-before;diff[2]-=toa+np.longdouble(mesh.area[0])*np.longdouble(t['sourceDelivery']);rel=np.asarray(abs(diff)/np.maximum(1.,abs(before)),float)
    if max(rel)>3e-11:raise ArithmeticError(('native whole pressure/water energy/J minus finite source',diff))
    hold['thermal']=t
    ar=dict(rad_ASR=fr['ASR'],rad_OLR=fr['OLR'],rad_sensible=fr['sensible'],rad_old_conductive=fr['conductive'],rad_surface=fr['surfaceHeat'],ext=ext,flux=t['soilFlux'][None,:],rad_layer=fr['layerHeat'],thermal_res=np.array([t['residual']]),s_pre_ground=sn,td1=tdn,record=np.array(record))
    st=dict(toa=float(toa),sourceDelivery=t['sourceDelivery'],localResidual=np.asarray(diff,float).tolist(),surfaceT=TS,liquid=L,ice=sg[:,0]-L,airV=qn[:,:,6].sum(axis=1),airIce=q164.atm.constituent(qn)[:,:,2].sum(axis=1),settled=fg['ice_settled'],evap=fg['evaporated'],dep=fg['deposited'],flux=ar['flux'],maxCellThermalResidual=abs(t['residual']))
    return qn,sg,tdn,st,ar
  return step

def native(st,src,x,rec,micro):
    Q,S,TD,y,T=st;before=q.total(Q,S,y,T,src,x);old=q164.step;hold={};q164.step=groundstep(T,src,hold)
    try:Qn,Sn,TDn,yn,meta=pore_step(Q,S,TD,y,x,rec,'sealed',min(rec[0],micro))
    finally:q164.step=old
    th=hold['thermal'];Tn=th['Tsrc'];res=q.total(Qn,Sn,yn,Tn,src,x)-before;res[2]-=np.longdouble(meta['toa'])
    if max(abs(res)/np.maximum(1.,abs(before)))>4e-11:raise ArithmeticError('joint full finite source+native atmosphere')
    return [Qn,Sn,TDn,yn,Tn],dict(meta,thermal=th,sourceFlux=th['sourceFlux'],resall=np.asarray(res,float))

def pair(states,domains,sources,w,rec,micro,tau,mode='joint'):
    if mode=='split':return b.step(states,domains,sources,w,rec,micro,tau)
    assert mode=='joint';B=b.book(states,domains,sources,w);first,F1,X1,M1,_=b.mix(states,domains,w,rec[0]/2,tau);nxt=[];metas=[]
    for st,xx,src in zip(first,domains,sources):
      new,meta=native(st,src,xx,rec,micro);nxt.append(new);metas.append(meta)
    last,F2,X2,M2,_=b.mix(nxt,domains,w,rec[0]/2,tau);toa=sum(wi*meta['toa']for wi,meta in zip(w,metas));res=b.book(last,domains,sources,w)-B;res[2]-=toa
    if max(abs(res)/np.maximum(1.,abs(B)))>4e-11:raise ArithmeticError('joint two-tile full book')
    return last,metas,toa,np.array([F1,F2]),np.array([X1,X2]),np.array([M1,M2]),np.asarray(res,float)

def geometry(index,f,enabled,refinement=1):
    base,orig,source,w,domains,states,sources=b.opening(index,f,enabled)
    if refinement==1:return base,orig,source,w,domains,states,sources
    if index!=4 or refinement not in (2,4):raise ValueError('only deep planar boundary mesh refinement')
    ar=np.load(D/'Q-170'/f"{base['source']}.npz");dz0=ar['dz'];lam=float(ar['lambda_'][base['cell']]);dz=np.r_[dz0[0],np.repeat(dz0[1:]/refinement,refinement)];K=lam/(.5*(dz[:-1]+dz[1:]));assert abs(dz.sum()-dz0.sum())<1e-14
    B=b.book(states,domains,sources,w)
    for i,(st,xx,src) in enumerate(zip(states,domains,sources)):
      xx['Cdeep']=np.repeat(xx['Cdeep']/refinement,refinement);xx['K']=K[None,:].copy();st[2]=np.repeat(st[2],refinement,axis=1);assert abs(float((m.h(st[2],MODE)@xx['Cdeep'])[0])-float(st[1][0,2]))<1e-6
      if len(st[-1]):
        src['index']=len(xx['Cdeep'])-1;src['bottomDz']=float(dz[-1]);src['connect']=src['fraction']/(.5*src['bottomDz']/src['lambdaSoil']+.5*(src['depth']/src['n'])/src['k']);src['depthCenter']=float(dz[:-1].sum()+.5*dz[-1])
    assert np.array_equal(b.book(states,domains,sources,w),B)
    return base,orig,source,w,domains,states,sources

def diagnostics(st,x,src):
 Q,S,TD,y,T=st;Qn,geo=b.atm.geometry(Q,x['z'],p);Ts,bulk,L=g.surface_decode(S,p,q182.CS,q182.CD);pp=q182.phase(y,x['V']);
 if len(T):
  Rg=.5*src['bottomDz']/src['lambdaSoil'];Rs=.5*(src['depth']/src['n'])/src['k'];face=(Rs*TD[0,src['index']]+Rg*T[0])/(Rg+Rs)
 else: face=0.
 return np.r_[Ts[0],pp[0],L[0],pp[3],TD.max(),geo['T'][0],S[0,0],geo['Pb'][0],face]
DIAG=['surfaceT','poreT','surfaceL','poreL','maxDry','airLowT','airHighT','surfaceW','airP','impliedContactFaceT']
