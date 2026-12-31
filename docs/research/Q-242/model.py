"""Finite two-condensed-phase stress only; no replacement or field prediction."""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
s=importlib.util.spec_from_file_location('q242_q236',D/'Q-236/model.py');x=importlib.util.module_from_spec(s);sys.modules[s.name]=x;s.loader.exec_module(x)
m=x.m;q=x.q;c=x.c
R,Rv,VI,VL,PR,TM,VA,PH=x.R,x.Rv,x.VI,x.VL,x.PR,x.TM,x.VA,x.PH
# These are NOT bounds at 273 K: alternate source anchors converted to
# ratio relative to HD at 273.15, deliberately transplanted as stress only.
beta_low=5.1e-11/917/x.hd(x.T0)[0]
beta_high=4.5e-8/917/x.hd(x.T0)[0]
beta_old=(.1e-3/22.414)/30/x.hd(x.T0)[0]
BETAS={'exclude':0.,'Ahn-inferred':beta_low,'Ahn-cited-ceiling':beta_high,'obsolete-ice-estimate':beta_old,'equal-solubility-stress':1.}
def coldstock():
 d,w,V,U=x.stock();return dict(d=d,w=w,V=V,U=U,C=0.)
def scale(r):return lambda T:(x.hd(T)[0]*r,x.hd(T)[1])
LAWS=dict(x.LAWS,HD078=scale(.78),HD12=scale(1.2))
def fixed(T,a,tag,F,A,v,law,beta):
 d,w,V,C=[a[k]for k in ('d','w','V','C')]
 nt=d/m.MD;N=tag*nt;ni=nt-N;nC=N-A
 I=(1-F)*(w-v);L=F*(w-v);effective=L+beta*I
 if min(I,L,A)<0 or not 0<v<w or nC<=0:raise ValueError('invalid fixed partition')
 G=V-I*VI-L*VL-A*VA
 if G<=0:raise ValueError('void')
 pv=v*Rv*T/G;pc=nC*R*T/G;pi=ni*R*T/G;pp=pv+pc+pi
 K,k=law(T);b=A/effective if effective else K*pc*math.exp(-(pp-PH)*VA/(R*T))
 bi=beta*b;Ai=I*bi;Al=L*b
 # Equal solute partial volume and equal dissolution enthalpy in both phases
 # are explicit stress assumptions, not measured ice material properties.
 U=d*q.CV*T+v*(q.old.hv(T)-Rv*T)+I*(q.old.hc(T,'ice')-PR*VI)+L*(q.old.hc(T,'liquid')-PR*VL)+A*(R*T*T*k+R*T-PH*VA)+C*T
 sr=m.CPM*math.log(T/TM)
 gasS=ni*(sr-R*math.log(pi/PR))+nC*(sr-R*math.log(pc/PR))
 aqS=sum(bj*(sr+R*math.log(Kj*PR)+R*T*k-R*(math.log(mj)-1)) for bj,Kj,mj in [(Al,K,b),(Ai,K*beta,bi)] if bj>0)
 S=gasS+aqS+v*q.s_v(T,pv)+I*q.s_c(T,'ice')+L*q.s_c(T,'liquid')-c.mixing0(nt,N)+C*math.log(T/TM)
 ri=Rv*T*(math.log(pv)-q.log_sat(T,'ice'))-(pp-PR)*VI+R*T*bi
 rl=Rv*T*(math.log(pv)-q.log_sat(T,'liquid'))-(pp-PR)*VL+R*T*b
 return dict(T=T,U=U,S=S,free=U-T*S,P=pp,pC=pc,pI=pi,pv=pv,v=v,i=I,l=L,N=N,D=A,Ai=Ai,Al=Al,gasC=nC,void=G,molalityI=bi,molalityL=b,
  muI=ri,muL=rl,aff=q.phase_delta(T,pp)-R*T*(b-bi),F=F,tag=tag,beta=beta,K=K)
def at(T,a,tag,F,law,beta):
 d,w,V,C=[a[k]for k in ('d','w','V','C')];nt=d/m.MD;N=tag*nt
 if not 273.10<=T<=310 or not 0<=beta<=1 or not 0<tag<min(1,m.MD/m.MC) or not 0<=F<=1 or N/w>.019:raise ValueError('outside diagnostic domain')
 K,k=law(T);iv=(1-F)*VI+F*VL;ls=(1-F)*q.log_sat(T,'ice')+F*q.log_sat(T,'liquid')
 ef=F+beta*(1-F)
 def vsolve(A):
  def res(v):
   G=V-(w-v)*iv-A*VA;pp=((nt-A)*R+v*Rv)*T/G
   return math.log(v*Rv*T/G)-ls-(pp-PR)*iv/(Rv*T)+m.MW*A/(w-v)
  return brentq(res,1e-20,w-1e-12,rtol=9e-16,xtol=5e-324)
 def cand(A):return fixed(T,a,tag,F,A,vsolve(A),law,beta)
 if ef==0:z=cand(0.)
 else:
  def res(A):
   # avoid fixed at A=N since zero gas partial pressure is inadmissible
   z=cand(A);return A-K*z['pC']*math.exp(-(z['P']-PH)*VA/(R*T))*ef*(w-z['v'])
  A=brentq(res,0.,min(np.nextafter(N,0.),.02*ef*w),rtol=9e-16,xtol=5e-324)
  z=cand(A)
 if z['P']>q.MAXP or max(z['molalityI'],z['molalityL'])>.02:raise ValueError('trace/pore bound')
 return z
def boundary(a,tag,F,law,beta):
 lo,hi=273.10,TM
 f=lambda T:at(T,a,tag,F,law,beta)['aff']
 T=brentq(f,lo,hi,xtol=1e-12,rtol=9e-16)
 return at(T,a,tag,F,law,beta)
def invert(a,tag,law,beta):
 start=boundary(a,tag,0.,law,beta);end=boundary(a,tag,1.,law,beta);E=a['U']
 if E<start['U']:
  if E<at(273.10,a,tag,0.,law,beta)['U']:return None,start,end
  z=at(brentq(lambda T:at(T,a,tag,0.,law,beta)['U']-E,273.10,start['T'],xtol=1e-12),a,tag,0.,law,beta)
 elif E>end['U']:
  if E>at(310.,a,tag,1.,law,beta)['U']:return None,start,end
  z=at(brentq(lambda T:at(T,a,tag,1.,law,beta)['U']-E,end['T'],310.,xtol=1e-12),a,tag,1.,law,beta)
 else:
  z=boundary(a,tag,brentq(lambda F:boundary(a,tag,F,law,beta)['U']-E,0.,1.,xtol=1e-13),law,beta)
 return z,start,end
def receiver_energy(T,b):
 # actual cold receiving gas + finite substrate; its tiny frost/water is
 # included once, no new energy, receiver is untagged (not composition claim).
 w=b['w']+b.get('frost',0.);V=b['V']+b.get('frost',0.)/917.
 z=q.at_equil(T,b['d'],w,V)
 return z['U']+b['C']*T
