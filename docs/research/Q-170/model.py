"""Activate only exact Q152 retained condensed water/enthalpy, not its fixed
mechanical/gauge stocks. Couple to actual Q164 TES layered heat. No pore vapor/
advective release without a finite pore-gas bank and validated exchange law."""
from pathlib import Path
from types import SimpleNamespace
import math,sys,importlib.util,json,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q164=load('q170_q164','Q-164/model.py');q149=q164.q149;q122=q164.q122;q116=q164.q116;coupled=q164.coupled;atm=q164.atm;ground=q164.ground;p=q164.p;G,CS,CD,OMEGA=q164.G,q164.CS,q164.CD,q164.OMEGA;q80=q122.q86.q80;q51=q80.q51
RHOI=917.;RHOL=1000.;TM=float(q51.TICE[-1]);HI=float(q51.HICE[-1]);HL=float(q51.HLIQ[0]);LAT=HL-HI;PREF=611.657
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def pore_phase(W,E,load):
 """Pure closed condensed phase Q51 tables; E includes declared reversible
 fixed-opening pressure excess-volume work on newly formed ice.
 Reference phase enthalpy unmodified; no pore-vapor stock or rate."""
 if W==0.:
  if abs(E)>1e-10:raise ValueError('zero pore mass with nonzero energy')
  return 0.,0.,0.,0.,0.
 if W<0 or not math.isfinite(E+load)or load<0 or load>=LAT:raise ValueError('invalid finite pore phase/work')
 h=E/W;hi=HI+load
 if h<q51.HICE[0]+load-1e-8 or h>q51.HLIQ[-1]+1e-8:raise ValueError('pore phase temperature outside original Q51')
 if h<hi:T=float(np.interp(h-load,q51.HICE,q51.TICE));I=W;L=0.
 elif h>HL:T=float(np.interp(h,q51.HLIQ,q51.TLIQ));I=0.;L=W
 else:T=TM;L=W*(h-hi)/(HL-hi);I=W-L
 pressureWork=I*load;thermal=E-pressureWork
 return T,I,L,thermal,pressureWork

def allocation(source='fast',mode='day',cv=1.008e6,nDeep=5,factor=1.,phi=.5,vapor=False):
 if vapor:raise ValueError('unsupported pore vapor/vent exchange: Q152 has no finite pore-gas inventory or transport law')
 if source not in ('fast','slow','limited_contact')or not 0<=factor<=1 or not .25<phi<=.8:raise ValueError('conditional pore geometry/contact; positive expansion reserve required')
 # For fast, identical Q164 opening geometry and finite local state. Other
 # branches reconstruct the same area partition from their actual Q152 end,
 # never combine outputs or add another Q149 activated stock.
 x=q164.opening('fast_retained',mode,cv,nDeep)
 f=D/'Q-152'/f'{source}-step5.npz';old=np.load(f,allow_pickle=False);r=next(a for a in json.load(open(D/'Q-152/results.json'))['cases']if a['label']==source);m=x['m'];j=x['parent'];A=m.area;z=x['z'];fp=x['fp'];frac=r['config']['fraction']
 if source!='fast':
  qG,sG,T,I,L=[old[k]for k in('globalQ1','globalS1','route_T1','route_I1','route_L1')];m0=fp['m'];q=np.repeat(qG[j:j+1],m.n,axis=0)
  for i in range(m.n):
   for k in range(2):q[i,k,1:4]=q164.rotate(q[i,k,1:4],m0.xyz[j],m.xyz[i])
  q,_=atm.geometry(q,z,p);s=np.zeros((m.n,4));Ts=T.ravel();W=(I+L).ravel()/A;Lf=L.ravel()/A
  for i in range(m.n):
   lf=Lf[i]/W[i] if W[i]>0 else (1. if Ts[i]>ground.Tm else 0.)
   s[i]=ground.surface_state(np.array([W[i]]),np.array([Ts[i]]),np.array([x['openingDeepT']]),SimpleNamespace(n=1),p,CS,CD,liquid_fraction=lf)[0]
  td=np.full_like(x['td'],x['openingDeepT']);B=q164.book_local(q,s,z,m);whole=old['book'].astype(np.longdouble);x.update(q=q,s=s,td=td,local0=B,outside=whole-B,whole0=whole,openingFineI=I,openingFineL=L,origParentQ=qG[j],openingTs=Ts)
 # Exact original Q152 pore mass/H and volume from one unique lineage.
 MW=old['pore_poreAfter'].ravel();PH=old['pore_poreHAfter'].ravel();front=old['pore_frontAfter'].ravel();tag=old['pore_poreTagAfter'].ravel()
 if not np.all(MW>0)or np.max(abs(MW-A*frac*.25*RHOL*front))>1e-6:raise ArithmeticError('actual Q152 finite pore geometry')
 edges=np.r_[0,np.cumsum(x['dz'])];over=np.maximum(0.,np.minimum(front[:,None],edges[1:])-edges[:-1]);weights=over/front[:,None]
 if np.max(abs(weights.sum(axis=1)-1.))>1e-12:raise ValueError('pore front outside supported thermal layers')
 W=(MW/A)[:,None]*weights;H=(PH/A)[:,None]*weights;tags=(tag/A)[:,None]*weights
 # Only actual fine projected contact geometry, hypothetical pore-solid
 # conductance proxy from TES dry lambda and half-cell thermal distance,
 # scaled by connected area and occupied-layer fraction. No k from TES.
 K=factor*x['lam'][:,None]*frac*over/x['dz'][None,:]/(.5*x['dz'][None,:])
 _,geom=atm.geometry(x['q'],z,p);loadP=geom['Pb'];load=(loadP-PREF)*(1/RHOI-1/RHOL)
 if np.any(load<0):raise ValueError('fixed pore pressure load below reference unsupported')
 # Opening all liquid required from actual Q152; no arbitrary phase reset.
 TI=np.zeros_like(W);II=np.zeros_like(W);LI=np.zeros_like(W)
 for i,k in np.ndindex(W.shape):TI[i,k],II[i,k],LI[i,k],_,_=pore_phase(float(W[i,k]),float(H[i,k]),float(load[i]))
 if np.any(II>1e-12):raise ArithmeticError('actual Q152 liquid pore opening not recovered')
 rf2=m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)
 poreB=np.array([0.,np.sum(MW,dtype=np.longdouble),np.sum(PH,dtype=np.longdouble),np.sum(np.longdouble(OMEGA)*rf2.astype(np.longdouble)*MW.astype(np.longdouble),dtype=np.longdouble)],np.longdouble)
 outside=x['outside']-poreB;B0=x['local0']+poreB
 if outside[1]<0 or abs(float((B0+outside)[1]-x['whole0'][1]))>.01:raise ArithmeticError('one disjoint pore activation')
 cap=frac*phi*over;T0=TI;vol=LI/RHOL+II/RHOI
 if np.any(vol>cap+1e-12):raise ValueError('insufficient declared pore expansion reserve')
 x.update(source=source,sourceSHA=sha(f),sourceQ152SHA=sha(D/'Q-152/results.json'),sourceFile=f.name,mode=mode,phi=phi,frac=frac,kHydraulic=r['config']['k'],Pc=r['config']['Pc'],factor=factor,poreW=W,poreH=H,poreTag=tags,poreFront=front,poreOverlap=over,poreCapacityVolume=cap,poreConductance=K,poreLoad=load,poreLoadP=loadP,poreInitialT=T0,poreInitialL=LI,poreInitialI=II,poreOriginalMass=MW,poreOriginalH=PH,poreOriginalTag=tag,poreRF2=rf2,poreB0=poreB,activeBook0=B0,outsideActive=outside)
 return x

def heat_pair(Es,Ep,Wp,K,dt,load,soilT,soilLo,soilHi):
 if Wp==0 or K==0.:return Es,Ep,0.,0.
 def Tp(h):return pore_phase(Wp,h,load)[0]
 loP=Wp*(float(q51.HICE[0])+load);hiP=Wp*float(q51.HLIQ[-1]);deltaT=Tp(Ep)-soilT(Es)
 if abs(deltaT)<=1e-13:return Es,Ep,0.,0.
 def fun(heat):return heat-dt*K*(Tp(Ep-heat)-soilT(Es+heat))
 if deltaT>0.:
  a=0.;b=min(Ep-loP,soilHi-Es)
  if b<0 or fun(b)<-1e-7:raise ValueError('pore/soil finite heat beyond phase domain')
 else:
  a=-min(hiP-Ep,Es-soilLo);b=0.
  if a>0 or fun(a)>1e-7:raise ValueError('pore/soil finite heat beyond phase domain')
 heat=brentq(fun,a,b,xtol=1e-10)if b>a else a
 if heat*deltaT< -1e-8:raise ArithmeticError('negative thermal dissipation')
 res=fun(heat)
 if abs(res)>2e-6:raise ArithmeticError(('pore implicit interface residual',res))
 return Es+heat,Ep-heat,heat,res

def phase_all(H,x):
 W=x['poreW'];T=np.zeros_like(W);I=np.zeros_like(W);L=np.zeros_like(W);Hth=np.zeros_like(W);work=np.zeros_like(W);vmax=np.zeros_like(W);vol=np.zeros_like(W)
 for i,k in np.ndindex(W.shape):
  T[i,k],I[i,k],L[i,k],Hth[i,k],work[i,k]=pore_phase(float(W[i,k]),float(H[i,k]),float(x['poreLoad'][i]))
  if W[i,k]>0:
   vol[i,k]=I[i,k]/RHOI+L[i,k]/RHOL;void=x['poreCapacityVolume'][i,k]-vol[i,k]
   if void< -1e-12:raise ValueError('pore ice expansion beyond declared finite void')
   # Hypothetical saturated gas-space vapor capacity ONLY. Q152 has no finite
   # pore gas reservoir; do not generate or vent this water.
   vmax[i,k]=float(ground.psat(float(T[i,k])))*max(0.,void)/(p.Rv*T[i,k])
 return T,I,L,Hth,work,vol,vmax

def book(q,s,H,x):
 b=q164.book_local(q,s,x['z'],x['m']);A=x['m'].area;b[1]+=x['poreB0'][1];b[2]+=np.sum(A[:,None].astype(np.longdouble)*H.astype(np.longdouble),dtype=np.longdouble);b[3]+=x['poreB0'][3];return b

def step(q,s,td,H,x,record):
 # Actual Q164 atmospheric/soil thermal update once. Then actual pore
 # enthalpy/finite thermal contact, followed by Q45 equilibrium phase of
 # exposed water (same water mass); feedback on next original Q164 step.
 before=book(q,s,H,x)
 qn,sn,tdn,st,ar=q164.step(q,s,td,x,record,True)
 m=x['m'];C=x['Cdeep'];W=x['poreW'];dt=record[0];Hs=H.copy();ss=sn.copy();ts=tdn.copy();Q=np.zeros_like(H);res=np.zeros_like(H)
 for i,k in np.ndindex(H.shape):
  if W[i,k]==0 or x['poreConductance'][i,k]==0:continue
  if k==0:
   F=ss[i,0];row=ss[i:i+1].copy()
   def soilT(E):
    row[0,1]=E
    return float(ground.surface_decode(row,p,CS,CD)[0][0])
   lo=CS*ground.Tlo+F*ground.hs(ground.Tlo,'ice',p);hi=CS*ground.Thi+F*ground.hs(ground.Thi,'liquid',p)
   ss[i,1],Hs[i,k],Q[i,k],res[i,k]=heat_pair(float(ss[i,1]),float(Hs[i,k]),float(W[i,k]),float(x['poreConductance'][i,k]),dt,float(x['poreLoad'][i]),soilT,lo,hi)
  else:
   cap=C[k-1];en=cap*ts[i,k-1]
   a,Hs[i,k],Q[i,k],res[i,k]=heat_pair(float(en),float(Hs[i,k]),float(W[i,k]),float(x['poreConductance'][i,k]),dt,float(x['poreLoad'][i]),lambda E:E/cap,cap*ground.Tlo,cap*ground.Thi)
   ts[i,k-1]=a/cap
 if x['factor']!=0.:ss[:,2]=ts@C
 # actual Q45 surface phase inverse. No premature vapor exchange and no
 # unsupported boiling (local atmospheric pressure actual).
 ST,TD,SL=ground.surface_decode(ss,p,CS,CD);_,geom=atm.geometry(qn,x['z'],p)
 if np.any((ss[:,0]>0)&(np.array([ground.psat(t)for t in ST])>=geom['Pb'])):raise ValueError('pore-heated surface boiling unsupported')
 Pt,Pi,Pl,Pth,Pwd,vol,vmax=phase_all(Hs,x)
 after=book(qn,ss,Hs,x);diff=after-before;diff[2]-=np.longdouble(st['toa']);rel=np.asarray(abs(diff)/np.maximum(1.,abs(before)),float)
 if max(rel)>3e-11:raise ArithmeticError('combined pore/surface/atmosphere heat book')
 oldSoil=np.column_stack((sn[:,1],tdn*C[None,:]));newSoil=np.column_stack((ss[:,1],ts*C[None,:]));err=(newSoil-oldSoil)+(Hs-H)
 if np.max(abs(err))>2e-7:raise ArithmeticError(('pairwise finite heat',float(np.max(abs(err)))))
 ar.update(poreH0=H,poreH1=Hs,poreT=Pt,poreI=Pi,poreL=Pl,poreThermalH=Pth,poreMechanicalWork=Pwd,poreVolume=vol,poreVapourCapacity=vmax,poreFlux=Q,poreInterfaceResidual=res,porePairResidual=err,postPoreS=ss,postPoreTd=ts,postPoreT=ST,postPoreL=SL,activeBook0=np.asarray(before,float),activeBook1=np.asarray(after,float))
 st.update(surfaceT=ST,liquid=SL,ice=ss[:,0]-SL,poreI=Pi,poreL=Pl,poreT=Pt,poreFlux=Q,porePressureWork=Pwd,poreVapourCapacity=vmax,localRelative=rel.tolist(),localResidual=np.asarray(diff,float).tolist(),maxPairResidual=float(np.max(abs(err))),maxImplicitResidual=float(np.max(abs(res))))
 return qn,ss,ts,Hs,st,ar
