"""Temperature-dependent homogeneous water-ice Mie, official IY11 compilation and strict Clapp mode.
No external data fetch at runtime; no extrapolation; no radius/temperature clipping.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,ctypes,subprocess,tempfile
from functools import lru_cache
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
CACHE=Path('/tmp/q144-source-cache');A=np.load(CACHE/'iy11.npz')['table'];W=A[:,0];TN=np.arange(160.,271.,10.);C={int(k):v for k,v in np.load(CACHE/'clapp95.npz').items()};CLT=np.arange(140.,211.,10.);cmin=max(v[0,0] for v in C.values());cmax=min(v[-1,0] for v in C.values());CLW=(10000/cmax,10000/cmin)
SIG=5.670374419e-8;HC_K=14387.76877;RHO=917.;CORE=.8;SOLT=5772.
BANDS=json.loads((D/'Q-13/energy/opacity.json').read_text())['bands'];BN=np.array([[b['lo'],b['hi']] for b in BANDS]);HINSON=np.array([[2.5,.98,.80],[1.313,.484,.809],[1.691,.516,.619],[.372,.437,.337]])
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def load(name,f):
 s=importlib.util.spec_from_file_location(name,f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
@lru_cache(maxsize=1)
def lib():
 # Compile independent actual Q14 source into a temporary local library, no repository mutation.
 name='/tmp/q144-mie-'+sha(P/'mie_bridge.cpp')[:12]+sha(D/'Q-14/ice/mie.cpp')[:12]+'.so'
 if not Path(name).exists():subprocess.run(['g++','-O3','-shared','-fPIC','-std=c++17',str(P/'mie_bridge.cpp'),'-o',name],check=True,capture_output=True)
 l=ctypes.CDLL(name);t=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');l.q144_mie.argtypes=[ctypes.c_int,t,t,t,t];l.q144_mie.restype=ctypes.c_int;return l

def ri(T,lam,source='compiled'):
 w=np.asarray(lam,float)
 if not np.all(np.isfinite(w)) or not math.isfinite(T):raise ValueError('finite RI coordinates')
 if source=='compiled':
  if not TN[0]<=T<=TN[-1] or np.any((w<W[0])|(w>W[-1])):raise ValueError('IY11 compiled domain T160–270K, wavelength .0443–2e6um')
  j=min(len(TN)-2,np.searchsorted(TN,T,side='right')-1);f=(T-TN[j])/10;lx=np.log(w);lq=np.log(W)
  n=(1-f)*np.interp(lx,lq,A[:,1+j])+f*np.interp(lx,lq,A[:,2+j]);k=np.exp((1-f)*np.interp(lx,lq,np.log(A[:,13+j]))+f*np.interp(lx,lq,np.log(A[:,14+j])))
 elif source=='measured':
  if not CLT[0]<=T<=CLT[-1] or np.any((w<CLW[0])|(w>CLW[1])):raise ValueError('Clapp95 direct laboratory common interval only, no gap filling')
  j=min(len(CLT)-2,np.searchsorted(CLT,T,side='right')-1);f=(T-CLT[j])/10;a=C[int(CLT[j])];b=C[int(CLT[j+1])];nu=10000/w
  n=(1-f)*np.interp(nu,a[:,0],a[:,1])+f*np.interp(nu,b[:,0],b[:,1]);k=(1-f)*np.interp(nu,a[:,0],a[:,3])+f*np.interp(nu,b[:,0],b[:,3]);
 else:raise ValueError('explicit data source')
 return n,k

def optical(T,r,lam,source='compiled'):
 # Mathematical sphere only. Coupled Q107 drag still <=35um; permit exploratory up to100um in actual Mie.
 if not math.isfinite(r) or not CORE<=r<=100:raise ValueError('sphere radius .8–100um, no clipping')
 w=np.atleast_1d(np.asarray(lam,float));n,k=ri(T,w,source);x=np.ascontiguousarray(2*math.pi*r/w);n=np.ascontiguousarray(n);k=np.ascontiguousarray(k);o=np.empty((len(w),3))
 if lib().q144_mie(len(w),x,n,k,o):raise ArithmeticError('Q14 Mie physical guard')
 E,A,G=o.T;S=E-A
 if not np.all(np.isfinite(o)) or np.any((E<=0)|(A<0)|(S<0)|(abs(G)>1)):raise ArithmeticError('Mie passivity')
 return np.column_stack((E,S,S*G)) # additive extensive moments, never average omega or g directly

def planck_lam(lam,T):
 x=HC_K/(lam*T);return np.where(x<700,lam**-5/np.expm1(np.minimum(x,700)),0.)
def planck_nu(nu,T):
 x=HC_K*nu/(10000*T);return np.where(x<700,nu**3/np.expm1(np.minimum(x,700)),0.)
def normalized(m):
 E,S,G=m;return np.array([E,S/E,G/S if S>0 else 0.])
def gauss_intervals(edges,n):
 x,w=np.polynomial.legendre.leggauss(n);lo,hi=edges[:-1],edges[1:];mid=(lo+hi)/2;half=(hi-lo)/2;return (mid[:,None]+half[:,None]*x).ravel(),(half[:,None]*w).ravel()
def solar(T,r,source='compiled',refine=1):
 # Legacy Hinson band exact 0.1–5 µm; measured-only source must reject, not borrow UV.
 lo,hi=.1,5.;ri(T,np.array([lo,hi]),source)
 # Bind all optical source nodes and subdivide uniformly in x for unresolved Mie oscillations.
 base=np.r_[lo,W[(W>lo)&(W<hi)],hi];dx=2*math.pi*r*(1/ base[:-1]-1/base[1:]);pieces=np.maximum(1,np.ceil(dx/(2/refine)).astype(int));edges=np.concatenate([1/np.linspace(1/a,1/b,k+1)[:-1] for a,b,k in zip(base[:-1],base[1:],pieces)]+[np.array([hi])]);edges[0]=lo;edges[-1]=hi
 lam,wt=gauss_intervals(edges,2);b=planck_lam(lam,SOLT)*wt;M=optical(T,r,lam,source);return (b@M/b.sum(),float(b.sum()),len(lam))
def band(T,r,lo,hi,source='compiled',refine=1,weighted=False):
 # Wavenumber cm^-1 average preserving Q125 band semantics; 0 lower bound handled explicitly via RI endpoint.
 # Unknown below .005 cm^-1 is not an optical extrapolation; supported portion normalized, unknown energy bounded below.
 if not 0<=lo<hi:raise ValueError('band range')
 L=max(lo,10000/W[-1]) if source=='compiled' else lo
 wl=10000/hi;wh=10000/L if L>0 else math.inf;ri(T,np.array([wl,wh]),source)
 knots=10000/W if source=='compiled' else np.unique(np.concatenate([v[:,0] for v in C.values()]));knots=np.sort(knots[(knots>L)&(knots<hi)]);edges=np.r_[L,knots,hi]
 if refine>1:edges=np.sort(np.r_[edges,(edges[1:]+edges[:-1])/2])
 nu,wt=gauss_intervals(edges,2);lam=10000/nu
 if weighted:wt=wt*planck_nu(nu,T)
 M=optical(T,r,lam,source);return wt@M/wt.sum()
@lru_cache(maxsize=128)
def properties(T,r,source='compiled',refine=1):
 # Strict direct measurement cannot produce broadband without explicit externally sourced gap treatment.
 sw,_,_=solar(T,r,source,refine);LW=np.array([band(T,r,lo,hi,source,refine) for lo,hi in BN]);tail=band(T,r,2000,10000/.1,source,refine,weighted=True)
 return sw,LW,tail

def partial(T,r,source='measured',refine=1):
 out=[]
 for lo,hi in BN:
  low=max(lo,cmin);high=min(hi,cmax)
  out.append([*(band(T,r,low,high,source,refine) if low<high else [-1]*3),(max(0.,high-low)/(hi-lo))])
 return np.array(out)
@lru_cache(maxsize=1)
def q125():return load('q144_q125',D/'Q-125/model.py')
def column_flux(Ts,T,q,N,S,mu,alb,source='compiled'):
 """Monochrome-to-band optical moments with real Q125 passive adding. No physical calibration claim."""
 C=q125();I=C.ice(q);T=np.asarray(T,float);N=np.asarray(N,float)
 if np.any((I>0)&(N<=0)) or np.any(N<0):raise ValueError('positive cloud needs finite inherited count')
 gt,pr=C.q119.gas_tau(T,q);B=C.q119.planck_full(np.r_[Ts,T]);CE=np.zeros_like(gt);CS=np.zeros_like(gt);CG=np.zeros_like(gt);swm=np.zeros((2,3));r=np.zeros(2);area=np.zeros(2)
 for j in np.flatnonzero(I>0):
  r[j]=(CORE**3+I[j]/(4*math.pi/3*RHO*N[j])*1e18)**(1/3)
  if r[j]>35:raise ValueError('Q107 coupled radius guard >35um; standalone Mie still possible')
  sw,b,tail=properties(float(T[j]),float(r[j]),source);area[j]=N[j]*math.pi*(r[j]*1e-6)**2;groups=np.vstack((b[C.q119.q89.idx],b[C.q119.OUT],tail));CE[j],CS[j],CG[j]=(groups*area[j]).T;swm[j]=sw*area[j]
 ext=gt+CE;w=np.divide(CS,ext,out=np.zeros_like(CS),where=ext>0);ga=np.divide(CG,CS,out=np.zeros_like(CG),where=CS>0);t,ww,gg=C.delta(ext,w,ga);R,Tr,Em=C.rt(t,ww,gg,C.MU_LW);src=Em*B[1:];U,Dn=C.stack(R,Tr,src,src,.96*B[0],.04);groundLW=float((Dn[0]-U[0]).sum());airLW=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U[2].sum())
 if S>0:
  a=np.stack([C.sw_slab(row[0],row[1]/row[0] if row[0]>0 else 0.,row[2]/row[1] if row[1]>0 else 0.,mu) for row in swm]);R,Tt,su,sd,di=a.T;direct=np.array([S*di[1]*di[0],S*di[1],S]);up=su*direct[1:];dn=sd*direct[1:];U,Dn=C.stack(R,Tt,up,dn,alb*direct[0],alb);groundSW=float((1-alb)*(Dn[0]+direct[0]));airSW=U[:2]+Dn[1:]+direct[1:]-U[1:]-Dn[:2]-direct[:2];ref=float(U[2]);
 else:groundSW=ref=0.;airSW=np.zeros(2)
 # Q114 matching legacy background split; actual cloud absorption separate.
 frac=(q[:,0]-q[:,5]);frac/=frac.sum();out=np.r_[groundLW,airLW,olr,.92*groundSW,.08*groundSW*frac+airSW,ref]
 if abs(out[:4].sum())>1e-9 or abs(out[4:].sum()-S)>1e-8:raise ArithmeticError('matched SW/LW book')
 return out,dict(r=r,area=area,sw=swm,ce=CE,cs=CS,cg=CG,gt=gt,pr=pr)
def legacy_flux(Ts,T,q,S,mu,alb):
 C=q125();G,A,O,_=C.lw(Ts,T,q,True);I=C.ice(q);tau=C.K0*2.5*I;Sg,Sa,ref,_=C.sw(S,mu,alb,tau,True);frac=q[:,0]-q[:,5];frac/=frac.sum();return np.r_[G,A,O,.92*Sg,.08*Sg*frac+Sa,ref]
def planck_fraction(nulo,nuhi,T):
 from scipy.integrate import quad
 a=HC_K*nulo/(10000*T);b=HC_K*nuhi/(10000*T)
 f=lambda x:x**3/math.expm1(x) if 0<x<700 else 0.
 return quad(f,a,min(b,700),epsabs=1e-13,epsrel=1e-11)[0]/(math.pi**4/15) if a<min(b,700) else 0.
def near_tail(T):return (HC_K*(10000/W[-1])/(10000*T))**3/(3*(math.pi**4/15))
def main():
 C=q125();micro=load('q144_micro',D/'Q-137/model.py');mesh,z,*_=C.Q.inputs();ar={};res=[];cases=[]
 # Legacy comparison with the same radius and T, but source / weighting are different.
 sw,b,tail=properties(180.,4.);sw2,b2,tail2=properties(180.,4.,refine=2)
 hw=np.array([normalized(sw),*[normalized(band(180.,4.,10000/h,10000/l,weighted=True)) for l,h in [(5,11.6),(11.6,20),(20,100)]]]);ar['legacyComparison']=np.stack((HINSON,hw));ar['legacyLW']=b;ar['legacyLWRefined']=b2
 # Actual Q138 born positive ice and inherited particle number, no temperature reset.
 for f in ['held1-step5','peri1-step4','heldslow-step8']:
  a=np.load(D/'Q-138'/f'{f}.npz');j=242;q=a['q'][j];s=a['s'][j];N=a['N'][j,:,2];Pa=np.array([micro.p.g*q[:,0].sum(),micro.p.g*q[1,0]]);T=np.array([micro.decode(q[l],Pa[l])[-1] for l in range(2)]);Ts=float(C.q114.ground.surface_decode(s[None],micro.p,C.q114.CS,C.q114.CD)[0][0]);rec=a['record'];sun=float(C.Q.q83.sun(mesh,rec)[j]);mu=sun/rec[3];lat=math.degrees(math.asin(mesh.xyz[j,2]));alb=.2 if lat>=50 else .3 if lat<=-50 else .23;new,book=column_flux(Ts,T,q,N,sun,mu,alb);old=legacy_flux(Ts,T,q,sun,mu,alb)
  I=C.ice(q);r=book['r'];idx=np.argmax(I);T0=T[idx];r0=r[idx];swm,bm,tailm=properties(float(T0),float(r0));swfine,bfine,tailfine=properties(float(T0),float(r0),refine=2)
  pp=partial(float(T0),float(r0),'measured');ar[f+'_q']=q;ar[f+'_s']=s;ar[f+'_N']=N;ar[f+'_T']=T;ar[f+'_old']=old;ar[f+'_new']=new;ar[f+'_direct']=pp;ar[f+'_band']=bm;ar[f+'_bandFine']=bfine;ar[f+'_solarMoment']=swm;ar[f+'_swFine']=swfine;ar[f+'_tail']=tailm;ar[f+'_tailFine']=tailfine
  for k,v in book.items():ar[f+'_'+k]=v
  cases.append(dict(name=f,cell=j,sourcePath='Q-138/'+f+'.npz',sourceSha=sha(D/'Q-138'/f'{f}.npz'),T=T.tolist(),Ts=Ts,N=N.tolist(),I=I.tolist(),r=r.tolist(),S=sun,mu=mu,alb=alb,SWtau=book['sw'][:,0].tolist(),oldSWtau=(C.K0*2.5*I).tolist(),old=old.tolist(),new=new.tolist(),SWmoment=normalized(swm).tolist(),LWmomentRefineMaxAbs=float(np.max(abs(bm-bfine))),solarMomentRefineMaxAbs=float(np.max(abs(swm-swfine))),PlanckDirectFraction=float(planck_fraction(cmin,cmax,T0)),thermalTailFraction=float(planck_fraction(2000,1e5,T0)),lowMissingFractionUpper=float(near_tail(T0))))
  print(f,cases[-1],flush=True)
 # Q143 particle source includes larger unsupported settling radii. Isolated mathematical optics only.
 Q=np.load(D/'Q-143/states.npz');R=json.load(open(D/'Q-143/results.json'));diagn=[]
 for name in ['case0_dynamic','case2_dynamic','case4_dynamic','case5_dynamic','case6_dynamic','case7_dynamic']:
  a=Q[name+'_hist'];row=a[-1];T,r,I,N=map(float,row[[2,6,8,10]]);r*=1e6;sw,b,tail=properties(T,r);D0=partial(T,r,'measured') if 140<=T<=210 else np.full((len(BN),4),-1.);ar[name+'_opt']=np.vstack((sw,b,tail));ar[name+'_direct']=D0;diagn.append(dict(case=name,T=T,r=r,I=I,N=N,SW=normalized(sw).tolist(),tauSW=float(sw[0]*N*math.pi*(r*1e-6)**2),dragDomain=r<=35,coreVolFraction=(CORE/r)**3,directPlanckFraction=planck_fraction(cmin,cmax,T) if T<=210 else 0.))
  print('Q143',diagn[-1],flush=True)
 # Exact dry parity on actual Q138 prebirth all-vapour state, inherited gas groups unchanged.
 a=np.load(D/'Q-138/held1-step5.npz');q=a['q0'][242];s=a['s0'][242];Pa=np.array([micro.p.g*q[:,0].sum(),micro.p.g*q[1,0]]);T=np.array([micro.decode(q[l],Pa[l])[-1] for l in range(2)]);Ts=float(C.q114.ground.surface_decode(s[None],micro.p,C.q114.CS,C.q114.CD)[0][0]);S=100.;mu=.4;alb=.23
 assert np.max(C.ice(q))<=0;new,_=column_flux(Ts,T,q,np.zeros(2),S,mu,alb);old=legacy_flux(Ts,T,q,S,mu,alb);ar['dryNew']=new;ar['dryOld']=old
 np.savez_compressed(P/'results.npz',**ar)
 out=dict(scope='IY11 compiled conditional full spectrum, strict Clapp direct subset; not measured full-spectrum calibration',legacyHinson=HINSON.tolist(),legacyIY11=hw.tolist(),legacySWRefineMax=float(np.max(abs(sw2-properties(180.,4.)[0]))),CLcommonWN=[float(cmin),float(cmax)],CLcommonLambda=list(map(float,CLW)),SWblackbodyFraction=planck_fraction(10000/5,10000/.1,SOLT),nativeBandCount=len(BN),dryParityMax=float(np.max(abs(new-old))),cases=cases,Q143=diagn,dataHashes={f.name:sha(f) for f in [CACHE/'iy11.npz',CACHE/'clapp95.npz']},sourceHashes={str(f.relative_to(D)):sha(f) for f in [D/'Q-14/ice/mie.cpp',D/'Q-125/model.py',D/'Q-13/energy/opacity.json',D/'Q-143/states.npz',P/'model.py',P/'mie_bridge.cpp']})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
