"""Finite, area-resolved Q214 source/receiver; no new energy or new material.
Two unresolved same-centroid tiles at the original Q170 location, full Q214
cold vertical/optics/soil/pore solver on each, conditional equal parcel
horizontal mixing. Neither a real geography nor a general 3D flow solver.
"""
from pathlib import Path
from types import SimpleNamespace
import importlib.util,sys,numpy as np,math,hashlib
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q282_q260',D/'Q-260/model.py'); a=importlib.util.module_from_spec(spec);sys.modules[spec.name]=a;spec.loader.exec_module(a)
e=a.e;m=e.m;q=e.q;q182=e.q182;atm=q182.atm;p=e.p;G=q182.G;SOL=e.SOL
KEYS=e.KEYS

def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def tile_domain(x,w):
    xx=x.copy(); A=float(x['m'].area[0]);xx['m']=SimpleNamespace(n=1,area=np.array([A*w]),xyz=x['m'].xyz.copy(),radius=x['m'].radius)
    return xx

def opening(index, f, source=True):
    x,st,src=e.opening(index)
    assert 0.1 <= f <= 1.
    if f<1.: weights=np.array([f,1-f])
    else: weights=np.array([1.])
    states=[]; sources=[]; domains=[]
    for i,w in enumerate(weights):
      ss=[v.copy() for v in st]; tt=src.copy(); domains.append(tile_domain(x,w))
      if i==0 and source:
        tt['fraction']/=w;tt['cap']=tt['cap']/w;tt['connect']/=w;tt['internal']/=w
        assert tt['fraction']<=1.000000000001
      else:
        tt['fraction']=0.; tt['n']=0;tt['cap']=np.zeros(0);tt['T']=np.zeros(0);tt['connect']=tt['internal']=0.;ss[-1]=np.zeros(0)
        for k in ('area','volume','sourceMassKg','sourceExcessJ','sourceAbsoluteJ'):tt[k]=0.
      states.append(ss);sources.append(tt)
    return x,st,src,weights,domains,states,sources

def book(states,domains,sources,weights):
    return np.sum([np.longdouble(w)*q.total(*st[:2],st[3],st[4],src,x)for w,st,src,x in zip(weights,states,sources,domains)],axis=0,dtype=np.longdouble)

def parts(states,domains,sources,weights):
    return np.sum([np.longdouble(w)*a.parts(st,x,src) for w,st,x,src in zip(weights,states,domains,sources)],axis=0,dtype=np.longdouble)

def mix(states,domains,weights,dt,tau):
    """Strictly finite, equal-mass exchange in each pressure layer.
    For each layer the per-original-area stocks are M_i=w_i*q_i.mass.
    The specific conservative fields relax by exp(-dt/tau) exactly. No net
    mass transport, no lateral gradient force. Infinite tau gives no-op;
    tau=0 gives ideal complete equilibrating mixture, not a physical rate.
    """
    if not math.isfinite(dt) or dt<0:raise ValueError('dt')
    if tau<0 or math.isnan(tau):raise ValueError('tau')
    if len(states)<2 or tau==math.inf or dt==0:
        return states,np.zeros((2,6)),np.zeros(2),np.zeros((2,2)),np.zeros((2,2))
    h,c=states; H,C=h[0],c[0]
    hmass=weights[0]*H[0,:,0];cmass=weights[1]*C[0,:,0]
    if np.any(hmass<=0) or np.any(cmass<=0): raise ValueError('mix donor stock')
    frac=1. if tau==0 else -math.expm1(-dt/tau)
    exchanges=hmass*cmass/(hmass+cmass)*frac
    packet=exchanges[:,None]*(H[0]/H[0,:,0,None]-C[0]/C[0,:,0,None]);packet[:,0]=0.
    if np.any(exchanges<0) or np.any(exchanges>=np.minimum(hmass,cmass)):raise ArithmeticError('finite equal parcel donor')
    hh=H.copy();cc=C.copy();hh[0]-=packet/weights[0];cc[0]+=packet/weights[1]
    # Each tile the phase field is re-equilibrated, because phase amounts
    # are not conserved across an exact mixture. q8 first six unchanged.
    outH,geoH=atm.geometry(hh,domains[0]['z'],p);outC,geoC=atm.geometry(cc,domains[1]['z'],p)
    assert np.array_equal(outH[:,:,:6],hh[:,:,:6]) and np.array_equal(outC[:,:,:6],cc[:,:,:6])
    delta=(weights[0]*(outH-H)+weights[1]*(outC-C))[0,:,:6]
    if np.max(abs(delta))>1.e-6:raise ArithmeticError(('horizontal conservative delta',delta))
    return [[outH,*h[1:]],[outC,*c[1:]]],packet[:,:6],exchanges,np.array([hmass,cmass]),np.array([geoH['T'][0],geoC['T'][0]])

def step(states,domains,sources,weights,rec,micro,tau):
    B=book(states,domains,sources,weights)
    first,F1,X1,M1,_=mix(states,domains,weights,float(rec[0])/2,tau)
    nxt=[];metas=[]
    for st,xx,src in zip(first,domains,sources):
      *new,meta=e.step(st,src,xx,rec,micro); nxt.append(new);metas.append(meta)
    last,F2,X2,M2,_=mix(nxt,domains,weights,float(rec[0])/2,tau)
    toa=sum(w*z['toa']for w,z in zip(weights,metas));res=book(last,domains,sources,weights)-B;res[2]-=toa
    if max(abs(res)/np.maximum(1.,abs(B)))>4e-11:raise ArithmeticError(('weighted full two-tile step',res))
    return last,metas,toa,np.array([F1,F2]),np.array([X1,X2]),np.array([M1,M2]),np.asarray(res,float)

def diagnostics(st,x):
    Q,S,TD,y,T=st;Qn,geo=atm.geometry(Q,x['z'],p); surfT,bulkT,surfL=e.g.surface_decode(S,p,q182.CS,q182.CD); pp=q182.phase(y,x['V']);
    return np.r_[surfT[0],bulkT[0],surfL[0],pp[0],pp[3],S[0,0],geo['T'][0],TD[0],pp[1],pp[-2]+pp[-1],geo['Pb'][0]]
DIAG=['surfaceT','bulkT','surfaceL','poreT','poreL','surfaceW','airLowT','airHighT',*[f'dryT{i}' for i in range(5)],'poreV','poreP','airP']
