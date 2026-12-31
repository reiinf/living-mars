"""Q105 entropy-admissible finite surface-latent donor phase and sensible heat + Q93 gas contact.
Conditional pressure-coordinate bulk/eddy exchange, not a 3-D circulation model.
"""
from pathlib import Path
import sys,importlib.util,json,hashlib,time
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;ROOT=D.parent.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q75=load('q81_q75',D/'Q-75/model.py');q70=q75.q70;bulk=load('q81_q75_bulk',D/'Q-75/bulk.py')
G,R,AREA,SIG,CP,TR,TOTAL=(getattr(q75,k) for k in ('G','R','AREA','SIG','CP','TR','TOTAL'))

# A is (...,2,3) [CO2 gas mass, inert mass, sensible/column enthalpy].
def vars(A,gamma):
 A=np.asarray(A);c=A[...,0];i=A[...,1];s=c+i
 if A.shape[-2:]!=(2,3) or np.any(~np.isfinite(A)) or np.any(c<0) or np.any(i<0) or np.any(s<=0):raise ValueError('finite positive atmospheric layer required')
 T=TR+A[...,2]/(CP*s);nc=gamma*i/(c+gamma*i);ps=G*s.sum(axis=-1);pi=G*s[...,1];pc=ps*(1-nc[...,0]);pu=pi*(1-nc[...,1]);columnNC=gamma*i.sum(axis=-1)/(c.sum(axis=-1)+gamma*i.sum(axis=-1))
 if np.any(~np.isfinite(T)) or np.any(T<80.) or np.any(T>400.):raise ValueError('air outside 80–400K conditional domain')
 return s,T,ps,pi,pc,pu,nc,columnNC

def geometry(A,gamma):
 """Q62 analytical isothermal pressure-coordinate U+G/H identity.
 Measured from local ground; no horizontal terrain potential/KE calculation.
 """
 s,T,ps,pi,pc,pu,nc,cn=vars(A,gamma);c=A[...,0];i=A[...,1];gasR=q70.RT*(c+gamma*i);PV=gasR*T;scale=PV/(G*s);height=scale[...,0]*np.log(ps/pi);B=pi*height
 U=A[...,2]-PV;Gpot=PV+np.stack((-B,B),axis=-1);E=U+Gpot
 return height,pi,PV,U,Gpot,E

def account(A,B,gamma):
 za,pa,_,_,_,Ea=geometry(A,gamma);zb,pb,_,_,_,Eb=geometry(B,gamma);work=.5*(pa+pb)*(zb-za);mass_phi=.5*(za+zb)*(pb-pa);dh=B[...,2]-A[...,2];de=Eb-Ea;res=de-dh-np.stack((-(work+mass_phi),work+mass_phi),axis=-1)
 return work,mass_phi,float(np.max(abs(res)))

def local_phase(U,A,m,C,gamma):
 """Actual finite Q70/Q75 complementarity with real upper overburden.
 Only lower CO2 gas may be withdrawn; upper/inert masses unchanged.
 """
 s,Ta,ps,pi,pc,pu,xnc,xcol=vars(A,gamma);c=A[:,0,0];i=A[:,0,1];upper=s[:,1];total=c+m;hg=q70.hg(Ta[:,0]);newc=c.copy();newm=m.copy();T=np.empty_like(U);active=total>0
 if np.any(~np.isfinite(U+m+C)) or np.any(m<0) or np.any(C<=0):raise ValueError('ground phase stock')
 T[~active]=TR+U[~active]/C[~active]
 if np.any(active):
  U0,c0,i0,m0,u0,C0,h0,tot=(a[active] for a in (U,c,i,m,upper,C,hg,total))
  def evaluate(gas):
   pv=G*(gas+i0+u0)*gas/(gas+gamma*i0);tf=q70.tf(pv);hs=q70.hs(tf);den=h0-hs
   if np.any(den<=0):raise ValueError('phase enthalpy ordering')
   raw=(C0*(tf-TR)-U0+m0*h0)/den;mass=np.maximum(raw,0.)
   dT=(1/(gas+i0+u0)+1/gas-1/(gas+gamma*i0))/q70.derivatives(tf)[0];dhs=CP-q70.derivatives(tf)[1];der=1+np.where(raw>0,(C0+mass*dhs)*dT/den,0.)
   return gas+mass-tot,tf,mass,der
  hi=tot.copy();fhi,thi,mhi,_=evaluate(hi);bare=mhi==0
  pmin=np.exp(q70.log_sat(85.))*1.00001/G;b=i0+u0-pmin;disc=np.sqrt(b*b+4*pmin*gamma*i0);lo=np.where(b>=0,np.divide(2*pmin*gamma*i0,disc+b,out=np.zeros_like(b),where=disc+b>0),.5*(disc-b))
  if np.any(lo<=0) or np.any(lo>hi):raise ValueError('lower gas cannot bracket supported 85K caloric domain')
  flo,*_=evaluate(lo)
  if np.any((flo>0)&~bare):raise ValueError('finite lower CO2 reservoir exhausted outside 85K caloric domain')
  gas=np.where(bare,hi,np.minimum(hi,np.maximum(lo,c0)));tol=32*np.finfo(float).eps*np.maximum(1,tot)
  for _ in range(12):
   residual,tf,mass,der=evaluate(gas);done=abs(residual)<=tol
   if np.all(done):break
   hi=np.where((residual>0)&~done,gas,hi);lo=np.where((residual<0)&~done,gas,lo);trial=gas-residual/der;trial=np.where((trial>lo)&(trial<hi),trial,.5*(hi+lo));gas=np.where(done,gas,trial)
  for _ in range(50):
   residual,tf,mass,_=evaluate(gas);done=abs(residual)<=tol
   if np.all(done):break
   hi=np.where((residual>0)&~done,gas,hi);lo=np.where((residual<0)&~done,gas,lo);gas=np.where(done,gas,.5*(hi+lo))
  residual,tf,mass,_=evaluate(gas);conserved=tot-gas
  if np.max(abs(residual)/np.maximum(1,tot))>1e-12 or np.any(conserved<0) or np.max(abs(conserved-mass)/np.maximum(1,tot))>1e-12:raise ValueError('actual finite lower phase root residual')
  newc[active]=gas;newm[active]=conserved;T[active]=np.where(conserved>0,tf,TR+(U0+(conserved-m0)*h0)/C0)
 dm=newm-m;nextU=U+dm*hg;B=A.copy();B[:,0,0]=newc;B[:,0,2]-=dm*hg;expected=C*(T-TR);frost=newm>0
 if frost.any():expected[frost]+=newm[frost]*q70.hs(T[frost])
 if np.any(T<80) or np.any(T>400) or np.any(~np.isfinite(T)):raise ValueError('ground temperature outside domain')
 vars(B,gamma);return nextU,B,newm,T,dm,float(np.max(abs(nextU-expected))),float(np.max(abs(newc+newm-total)))

legacy_phase=local_phase
phase_kernel=load('q105_phase',P/'phase.py')
def donor_phase(U,A,m,C,gamma):return phase_kernel.solve(sys.modules[__name__],U,A,m,C,gamma)
def finite_sensible(U,A,m,C,h,gamma):return phase_kernel.sensible(sys.modules[__name__],U,A,m,C,h,gamma)

class Horizontal:
 """Q75 actual effective bulk/tracer packet extension to both levels.
 Total-column normalized gradient drives one donor fraction; packet carries
 all six layer-extensive columns, no artificial interlayer exchange.
 """
 def __init__(self,grid,kbulk,ktracer):
  if not np.isfinite(kbulk) or kbulk<0 or not np.isfinite(ktracer) or ktracer<0:raise ValueError('horizontal coefficient')
  self.W=np.array([v['w'] for v in grid]);self.pf=np.array([v['pFactor'] for v in grid]);self.a=self.W*self.pf;self.tracer=q75.Exchange(grid,ktracer);n=len(grid);ctr=np.array([.5*(v['u']+v['v']) for v in grid]);x=np.array([v['v'] for v in grid[:-1]]);self.K=kbulk/R**2*(1-x*x)/(2*np.diff(ctr));self.rate=self.K*(1/self.a[:-1]+1/self.a[1:]);self.even=np.arange(0,n-1,2);self.odd=np.arange(1,n-1,2)
 def transfer(self,A,dt):
  if not np.isfinite(dt) or dt<0:raise ValueError('horizontal dt')
  if np.any(~np.isfinite(A)) or np.any(A[:,:,:2]<0):raise ValueError('horizontal stock')
  X=self.W[:,None]*A.reshape(len(self.W),6);before=X.copy();M=self.tracer.matrix(dt/2);X=M@X;steps=max(1,int(np.ceil(dt*np.max(self.rate)/.5)));h=dt/steps;gross=0.
  def pair(j,t):
   nonlocal gross
   if not len(j):return
   o=j+1;s=X[:,0]+X[:,1]+X[:,3]+X[:,4];a,b=self.a[j],self.a[o];f=(s[j]/a-s[o]/b)*(a*b/(a+b))*(-np.expm1(-self.rate[j]*t));donor=np.where(f>=0,j,o);recv=np.where(f>=0,o,j);frac=np.divide(abs(f),s[donor],out=np.zeros_like(f),where=s[donor]>0);gross=max(gross,float(frac.max()));
   if np.any(frac<0)|np.any(frac>1):raise ArithmeticError('horizontal donor')
   pack=frac[:,None]*X[donor];X[donor]-=pack;X[recv]+=pack
  if np.max(self.rate)>0:
   for _ in range(steps):pair(self.even,h/2);pair(self.odd,h);pair(self.even,h/2)
  X=M@X;err=float(np.max(abs(np.sum(X,axis=0)-np.sum(before,axis=0))/np.maximum(1,np.sum(abs(before),axis=0))))
  out=(X/self.W[:,None]).reshape(A.shape)
  if np.any(out[:,:,:2]<0):raise ArithmeticError('horizontal negative inventory')
  return out,err,gross

def vertical(A,dt,f,bulk_rate,mix_rate):
 """Finite net layer-partition relaxation and independent equal-mass mixing.
 Bulk relaxation target is pressure-coordinate layer fraction (not p or composition).
 Actual donor species and H transfer; exchange preserves total column mass/E exactly.
 """
 if not 0<f<1 or dt<0 or not np.isfinite(dt) or np.any(~np.isfinite(bulk_rate)) or np.any(~np.isfinite(mix_rate)) or np.any(np.asarray(bulk_rate)<0) or np.any(np.asarray(mix_rate)<0):raise ValueError('vertical controls')
 B=A.copy();s=B[:,:,:2].sum(axis=2);tot=s.sum(axis=1);d=(f*tot-s[:,0])*(-np.expm1(-np.asarray(bulk_rate)*dt));src=(d>=0).astype(int);dst=1-src;j=np.arange(len(A));frac=np.divide(abs(d),s[j,src],out=np.zeros_like(d),where=s[j,src]>0)
 if np.any(frac>1) or np.any(frac<0):raise ArithmeticError('vertical donor')
 packet=frac[:,None]*B[j,src];B[j,src]-=packet;B[j,dst]+=packet
 ss=B[:,:,:2].sum(axis=2);mass=(ss[:,0]*ss[:,1]/ss.sum(axis=1))*(-np.expm1(-np.asarray(mix_rate)*dt));fr=mass[:,None]/ss;pack=B*fr[:,:,None];B=B-pack+pack[:,::-1,:]
 if np.any(B[:,:,:2]<0):raise ArithmeticError('vertical negative stock')
 err=float(np.max(abs(B.sum(axis=1)-A.sum(axis=1))/np.maximum(1,np.sum(abs(A),axis=1))))
 return B,err,float(max(np.max(frac),np.max(fr))),d,mass

def radiation(T,Ta,A,m,solar,W,lat,gamma,H=.1):
 """Q70 gray total alpha with actual layer mass fractions; exact equal-Ta reduction."""
 s=A[:,:,:2].sum(axis=2);c=A[:,:,0].sum(axis=1);i=A[:,:,1].sum(axis=1);pcglob=q75.pressure(np.array(W@c),np.array(W@i),gamma)[1];pm=pcglob/100
 tau=.004*(600 if pm<6 else pcglob)**.4551*(pm/6 if pm<6 else 1);alpha=2*(1-1/(1+.75*tau))
 if not 0<=alpha<1:raise ValueError('Q70 gray radiation range')
 f=s/s.sum(axis=1)[:,None];a=1-(1-alpha)**f;al,au=a.T;alb_b=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);alb_i=np.where(lat>0,.39,.51);eps_i=np.where(lat>0,.84,.87);frac=m/(1+m);alb=alb_b+frac*(alb_i-alb_b);eps=.96+frac*(eps_i-.96);ASR=(1-alb)*solar
 em=SIG*Ta**4*a;El,Eu=em.T;D=El+(1-al)*Eu;surface_up=eps*SIG*T**4+(1-eps)*D;lower_up=El+(1-al)*surface_up;olr=Eu+(1-au)*lower_up
 sensible=H*(Ta[:,0]-T);surf=.92*ASR+eps*D-eps*SIG*T**4+sensible;air=.08*ASR[:,None]*f+np.column_stack((al*(surface_up+Eu)-2*El-sensible,au*lower_up-2*Eu))
 res=float(np.max(abs(surf+air.sum(axis=1)-(ASR-olr))))
 return surf,air,olr,ASR,res

def entropy_interface(A,gamma):
 """Extensive ideal gas sensible + mixing entropy at common interface Pi.
 Species offsets cancel for conservative packets; cp same Q81 assumption.
 """
 s,T,ps,pi,*_=vars(A,gamma)
 c,i=A[:,:,0],A[:,:,1];n=c+gamma*i
 xc=c/n;xi=gamma*i/n
 def xlog(x):return np.where(x>0,x*np.log(np.where(x>0,x,1.)),0.)
 return (CP*s*np.log(T)-q70.RT*(n*np.log(pi[:,None])+n*(xlog(xc)+xlog(xi)))).sum(axis=1)

def entropy_column(A,gamma):
 """Pressure-coordinate isothermal column integral; not a convection theorem."""
 s,T,ps,pi,*_=vars(A,gamma)
 c,i=A[:,:,0],A[:,:,1];n=c+gamma*i
 xc=c/n;xi=gamma*i/n
 def xlog(x):return np.where(x>0,x*np.log(np.where(x>0,x,1.)),0.)
 delta=np.log1p(s[:,0]/s[:,1])
 meanlog=np.column_stack((np.log(pi)+ps/(ps-pi)*delta-1,np.log(pi)-1))
 return (CP*s*np.log(T)-q70.RT*(n*meanlog+n*(xlog(xc)+xlog(xi)))).sum(axis=1)

def contrast(A,gamma):
 """Positive if lower gas has higher R*T, thus less density at interface."""
 s,T,*_=vars(A,gamma)
 rt=q70.RT*(A[:,:,0]+gamma*A[:,:,1])/s*T
 return (rt[:,0]-rt[:,1])/np.maximum(rt[:,0],rt[:,1])

def adjust(A,gamma,tol=2e-13):
 """Equal-mass opposite shared packets; smallest t in [0,1] reaching neutrality.
 No change to stable rows, layer masses, column species, or column H.
 """
 d=contrast(A,gamma);idx=np.flatnonzero(d>tol);out=A.copy()
 if not len(idx):return out,dict(cells=0,packet=0.,maxfrac=0.,res=0.,interfaceGain=0.,columnMin=0.,columnLoss=0,postMax=float(np.max(d)))
 X=A[idx];s=X[:,:,:2].sum(axis=2);cap=s[:,0]*s[:,1]/s.sum(axis=1);fr=cap[:,None]/s
 P=X*fr[:,:,None];delta=P[:,::-1,:]-P
 # Product difference factors exactly into (1-t)[(1-t)D0+tD1].
 # R and T are affine because equal mass packets preserve each layer mass.
 T=TR+X[:,:,2]/(CP*s);Ri=q70.RT*(X[:,:,0]+gamma*X[:,:,1])/s
 w=s/s.sum(axis=1)[:,None];Rbar=np.sum(w*Ri,axis=1);Tbar=np.sum(w*T,axis=1)
 D0=Ri[:,0]*T[:,0]-Ri[:,1]*T[:,1];D1=Rbar*(T[:,0]-T[:,1])+Tbar*(Ri[:,0]-Ri[:,1])
 t=np.ones(len(X));interior=D1<0;t[interior]=D0[interior]/(D0[interior]-D1[interior]);Y=X+t[:,None,None]*delta;out[idx]=Y
 post=contrast(out,gamma);ei=entropy_interface(Y,gamma)-entropy_interface(X,gamma);ec=entropy_column(Y,gamma)-entropy_column(X,gamma)
 err=float(np.max(abs(Y.sum(axis=1)-X.sum(axis=1))/np.maximum(1,np.sum(abs(X),axis=1))))
 if np.max(post)>tol or err>2e-13 or np.any(Y[:,:,:2]<0) or np.min(ei)<-1e-7:raise ValueError('convective packet guard')
 return out,dict(cells=len(idx),packet=float(np.sum(t*cap)),maxfrac=float(np.max(t[:,None]*fr)),res=err,interfaceGain=float(np.sum(ei)),columnMin=float(np.min(ec)),columnLoss=int(np.sum(ec < -1e-7)),postMax=float(np.max(post)))

packet_adjust=adjust
def adjust(A,gamma,tol=2e-13):
 d=contrast(A,gamma);s,T,*_=vars(A,gamma)
 R=q70.RT*(A[:,:,0]+gamma*A[:,:,1])/s
 heat=(d>tol)&(R[:,0]<=R[:,1]);packet=(d>tol)&~heat
 B=A.copy();stats=dict(cells=0,packet=0.,maxfrac=0.,res=0.,interfaceGain=0.,columnMin=0.,columnLoss=0,postMax=0.,heatCells=0,heatJm2=0.,columnGain=0.,interfaceMin=0.)
 if np.any(heat):
  X=A[heat];ss=s[heat];rr=R[heat];tt=T[heat]
  Q=(rr[:,0]*tt[:,0]-rr[:,1]*tt[:,1])/(rr[:,0]/(CP*ss[:,0])+rr[:,1]/(CP*ss[:,1]))
  # Neutrality remains at Tl' >= Tu' because Rl <= Ru.
  Y=X.copy();Y[:,0,2]-=Q;Y[:,1,2]+=Q;B[heat]=Y
  tn=vars(Y,gamma)[1]
  assert np.all(Q>=0) and np.all(tn[:,0]+1e-10>=tn[:,1])
  stats['heatCells']=len(Q);stats['heatJm2']=float(Q.sum())
 if np.any(packet):
  Y,st=packet_adjust(A[packet],gamma,tol);B[packet]=Y
  stats.update(st)
 idx=heat|packet
 if np.any(idx):
  X=A[idx];Y=B[idx];di=entropy_interface(Y,gamma)-entropy_interface(X,gamma);dc=entropy_column(Y,gamma)-entropy_column(X,gamma)
  err=float(np.max(abs(X.sum(1)-Y.sum(1))/np.maximum(1,abs(X).sum(1))))
  stats.update(cells=int(idx.sum()),res=err,interfaceGain=float(di.sum()),columnMin=float(dc.min()),columnLoss=int(np.sum(dc<-1e-7)),columnGain=float(dc.sum()),interfaceMin=float(di.min()))
  if np.min(di)<-1e-7 or np.min(dc)<-1e-7 or err>2e-13:raise ValueError('entropy-admissible finite contact guard')
 post=contrast(B,gamma);stats['postMax']=float(post.max())
 if post.max()>tol or np.any(B[:,:,:2]<0):raise ValueError('entropy contact neutral guard')
 return B,stats

def ground_state(U,m,C,guess):
 """Diagnostic inversion of frozen solid mass before phase projection, no changes
 to actual state/acceptance. Extrapolation outside supported frost domain omitted."""
 T=TR+U/C;ix=m>0
 if np.any(ix):
  a=U[ix];b=m[ix];c=C[ix];t=np.clip(guess[ix],85.,200.)
  for _ in range(8):
   e=c*(t-TR)+b*q70.hs(t)-a
   v=c+b*(CP-q70.derivatives(t)[1])
   t=np.clip(t-e/v,85.,200.)
   if np.max(abs(e))<1e-6:break
  T[ix]=t
 valid=np.isfinite(T)&(T>0)
 if np.any(ix):
  err=C[ix]*(T[ix]-TR)+m[ix]*q70.hs(T[ix])-U[ix]
  valid[ix]&=abs(err)<1e-4
 return T,valid

def ground_entropy(T,m,C):
 """Ground sensible plus CO2 ice at chemical-potential matched saturation.
 Fixed reference 1K,1Pa shared with gas entropy; species offsets cancel."""
 out=C*np.log(T);ix=m>0
 if np.any(ix):
  t=T[ix];out[ix]+=m[ix]*(CP*np.log(t)-q70.RT*q70.log_sat(t)-q70.latent(t)/t)
 return out

def phase_audit(U,A,m,U1,B,m1,T1,dm,C,gamma):
 # Only actual finite phase transfers at >1e-10 kg/m²; tiny/no mass
 # events tracked as excluded. Do not repair a thermodynamic negative result.
 ix=np.flatnonzero(abs(dm)>1e-10)
 out=dict(phaseEvents=len(ix),phaseAuditMissing=0,phaseTiny=int(np.count_nonzero((abs(dm)<=1e-10)&(dm!=0))),phaseAudited=0,phaseSMin=0.,phaseSNegative=0,phaseSGain=0.,phaseInterfaceMin=0.,phaseInterfaceNegative=0,phaseInterfaceGain=0.,phaseCandidates=0,phaseMoved=0,phaseAffinityBlocked=0,phaseAffinityLimited=0,phaseTempLimited=0,phaseFrostExhausted=0,phaseUnsaturated=0,phaseZeroGasFrost=0,phaseResidualMax=0.,phaseDonorEntropyMin=0.,phaseDonorEntropyGain=0.,phaseDonorEntropyNegative=0,phaseSublimated=0.,phaseCondensed=0.,phaseLatentGroundJm2=0.,heatTransfer=0.,heatSMin=0.,heatSGain=0.,heatSNegative=0,heatResidual=0.)
 if not len(ix):return out
 t,valid=ground_state(U[ix],m[ix],C[ix],T1[ix]);valid&=(T1[ix]>0)&((m1[ix]==0)|((T1[ix]>=85)&(T1[ix]<=200)))
 out['phaseAuditMissing']=int(np.sum(~valid));ix=ix[valid];t=t[valid]
 if not len(ix):return out
 dsground=ground_entropy(T1[ix],m1[ix],C[ix])-ground_entropy(t,m[ix],C[ix])
 dc=entropy_column(B[ix],gamma)-entropy_column(A[ix],gamma)+dsground
 di=entropy_interface(B[ix],gamma)-entropy_interface(A[ix],gamma)+dsground
 out.update(phaseAudited=len(ix),phaseSMin=float(dc.min()),phaseSNegative=int(np.sum(dc < -1e-7)),phaseSGain=float(dc.sum()),phaseInterfaceMin=float(di.min()),phaseInterfaceNegative=int(np.sum(di < -1e-7)),phaseInterfaceGain=float(di.sum()))
 return out

def run(n=18,steps=1374,years=3,f=.08,bulk_hours=6.,mix_hours=6.,north_mix_hours=None,kbulk=1e7,ktracer=1e6,forcing_input=None,phase=True,convection=True):
 F=forcing_input or q70.forcing(n,steps);W=np.array([x['w'] for x in F['grid']]);pf=np.array([x['pFactor'] for x in F['grid']]);lat=np.array([x['lat'] for x in F['grid']]);a=np.asarray(F['normal']);end=np.asarray(F['end']);dt=F['dtSeconds'];inert=100*F['noncondensables']['b']/G;gamma=F['noncondensables']['n']/F['noncondensables']['b'];Horz=Horizontal(F['grid'],kbulk,ktracer)
 def rate(x):return 0. if x is None else 1/(3600*x)
 vr=rate(bulk_hours);mr=np.full(n,rate(mix_hours));
 if north_mix_hours is not None:mr[lat>0]=rate(north_mix_hours)
 fractions=np.array([f,1-f]);c=TOTAL*pf[:,None]*fractions;i=inert*pf[:,None]*fractions;A=np.stack((c,i,(c+i)*q70.hg(195.)),axis=2);m=np.zeros(n);T=np.full(n,195.);C=np.full(n,250*np.sqrt(F['yearDays']*86400/np.pi));U=C*(T-TR);initial=W@(U+A[:,:,2].sum(axis=1));
 e_budget=0.;massres=0.;inertres=0.;energyres=0.;phaseE=0.;phaseM=0.;transferres=0.;transfergross=0.;radres=0.;interface_res=0.;interface_work=0.;interface_phi=0.;minC=float(c.min());minI=float(i.min());minAir=195.;maxAir=195.;minT=float(T.min());retr=0;substeps=0;yearEnd=[];last=[];diagUpperSuper=0;diagLowerSuper=0;diagCellsteps=0;minUpperDep=0.;minLowerDep=0.;maxFrostResidual=0.; convstats=dict(cells=0,packet=0.,maxfrac=0.,res=0.,interfaceGain=0.,columnMin=0.,columnLoss=0,postMax=0.,maxIterations=0,heatCells=0,heatJm2=0.,columnGain=0.,interfaceMin=0.,phaseEvents=0,phaseAuditMissing=0,phaseTiny=0,phaseAudited=0,phaseSMin=0.,phaseSNegative=0,phaseSGain=0.,phaseInterfaceMin=0.,phaseInterfaceNegative=0,phaseInterfaceGain=0.,phaseCandidates=0,phaseMoved=0,phaseAffinityBlocked=0,phaseAffinityLimited=0,phaseTempLimited=0,phaseFrostExhausted=0,phaseUnsaturated=0,phaseZeroGasFrost=0,phaseResidualMax=0.,phaseDonorEntropyMin=0.,phaseDonorEntropyGain=0.,phaseDonorEntropyNegative=0,phaseSublimated=0.,phaseCondensed=0.,phaseLatentGroundJm2=0.,heatTransfer=0.,heatSMin=0.,heatSGain=0.,heatSNegative=0,heatResidual=0.)
 def merge(stats,new):
  for k in ('cells','packet','interfaceGain','columnLoss','heatCells','heatJm2','columnGain','phaseEvents','phaseAuditMissing','phaseTiny','phaseAudited','phaseSNegative','phaseSGain','phaseInterfaceNegative','phaseInterfaceGain','phaseCandidates','phaseMoved','phaseAffinityBlocked','phaseAffinityLimited','phaseTempLimited','phaseFrostExhausted','phaseUnsaturated','phaseZeroGasFrost','phaseDonorEntropyGain','phaseDonorEntropyNegative','phaseSublimated','phaseCondensed','phaseLatentGroundJm2','heatTransfer','heatSGain','heatSNegative'):stats[k]+=new.get(k,0)
  for k in ('maxfrac','res','postMax','maxIterations','phaseResidualMax','heatResidual'):stats[k]=max(stats[k],new.get(k,0))
  for k in ('columnMin','interfaceMin','phaseSMin','phaseInterfaceMin','phaseDonorEntropyMin','heatSMin'):stats[k]=min(stats[k],new.get(k,0))
 def step(U,A,m,T,h,solar):
  cs=dict(cells=0,packet=0.,maxfrac=0.,res=0.,interfaceGain=0.,columnMin=0.,columnLoss=0,postMax=0.,maxIterations=0,heatCells=0,heatJm2=0.,columnGain=0.,interfaceMin=0.,phaseEvents=0,phaseAuditMissing=0,phaseTiny=0,phaseAudited=0,phaseSMin=0.,phaseSNegative=0,phaseSGain=0.,phaseInterfaceMin=0.,phaseInterfaceNegative=0,phaseInterfaceGain=0.,phaseCandidates=0,phaseMoved=0,phaseAffinityBlocked=0,phaseAffinityLimited=0,phaseTempLimited=0,phaseFrostExhausted=0,phaseUnsaturated=0,phaseZeroGasFrost=0,phaseResidualMax=0.,phaseDonorEntropyMin=0.,phaseDonorEntropyGain=0.,phaseDonorEntropyNegative=0,phaseSublimated=0.,phaseCondensed=0.,phaseLatentGroundJm2=0.,heatTransfer=0.,heatSMin=0.,heatSGain=0.,heatSNegative=0,heatResidual=0.)
  def equilibrium(U,A,m,T):
   pe=pm=0.
   for it in range(40):
    if phase:
     U0,A00,m0=U,A,m;U,A,m,T,dm,pe0,pm0,ds=donor_phase(U,A,m,C,gamma);merge(cs,ds);pe=max(pe,pe0);pm=max(pm,pm0);merge(cs,phase_audit(U0,A00,m0,U,A,m,T,dm,C,gamma))
    else:T=TR+U/C;vars(A,gamma)
    if not convection:return U,A,m,T,pe,pm
    B,new=adjust(A,gamma);new['maxIterations']=it+1;merge(cs,new)
    if new['cells']==0:return U,A,m,T,pe,pm
    A=B
   raise ValueError('coupled convection and frost did not settle')
  # Half horizontal+vertical then phase, actual radiative step, then half
  # vertical+horizontal and phase. All energy exchange goes through H.
  A0=A.copy();A,he,hg=Horz.transfer(A,h/2);A,ve,vg,d,swap=vertical(A,h/2,f,vr,mr)
  U,A,m,T,pe1,pm1=equilibrium(U,A,m,T)
  Ta=vars(A,gamma)[1];surf,air,olr,ASR,re= radiation(T,Ta,A,m,solar,W,lat,gamma,H=0.);s=A[:,:,:2].sum(axis=2)
  if np.any(abs(h*air/(CP*s))>20.):raise ValueError('explicit air radiative step too large')
  U=U+h*surf;A=A.copy();A[:,:,2]+=h*air;U,A,hs=finite_sensible(U,A,m,C,h,gamma);merge(cs,hs)
  U,A,m,T,pe2,pm2=equilibrium(U,A,m,T)
  A,ve2,vg2,d,swap=vertical(A,h/2,f,vr,mr);A,he2,hg2=Horz.transfer(A,h/2)
  U,A,m,T,pe3,pm3=equilibrium(U,A,m,T)
  if np.any(~np.isfinite(T)) or np.any(T<80) or np.any(T>400):raise ValueError('ground domain')
  work,phi,intres=account(A0,A,gamma)
  return U,A,m,T,h*(W@(ASR-olr)),h*(W@olr),h*(W@ASR),max(he,he2,ve,ve2),max(hg,hg2,vg,vg2),max(pe1,pe2,pe3),max(pm1,pm2,pm3),re,intres,float(W@work),float(W@phi),cs
 for year in range(years):
  st=(A.copy(),m.copy(),T.copy());last=[]
  for j,solar in enumerate(a[:,2:]):
   remain=dt;olr=asr=0.
   while remain>1e-7:
    h=remain;E0=W@(U+A[:,:,2].sum(axis=1))
    while True:
     try:ans=step(U,A,m,T,h,solar);break
     except (ValueError,FloatingPointError) as ex:
      h*=.5;retr+=1
      if h<.01:
       # Diagnostic only: exact last accepted state/actual chronology before failed trial.
       snap=dict(year=year+1,Ls=float(end[j]),macroIndex=j,dt=float(dt),remaining=float(remain),nextRejectedHalf=float(h),reason=str(ex),U=U.tolist(),A=A.tolist(),frost=m.tolist(),T=T.tolist(),C=C.tolist(),gamma=gamma,solar=np.asarray(solar).tolist(),W=W.tolist(),lat=lat.tolist(),acceptedSubsteps=substeps,retries=retr,massClosureKgM2=massres,inertClosureKgM2=inertres,energyClosureJm2=energyres,energyCumulativeRelative=float(abs(W@(U+A[:,:,2].sum(axis=1))-initial-e_budget)/max(1,abs(initial),abs(e_budget))),convectiveStats=convstats)
       (P/'failure-state.json').write_text(json.dumps(snap,indent=2,allow_nan=False))
       if last:
        yy=np.asarray(last);np.savez_compressed(P/'failure-accepted-series.npz',Ls=yy[:,0],columns=yy)
       raise RuntimeError(f'finite two-layer guard failed yr{year+1} Ls{end[j]:.6g}, min lower CO2 {A[:,0,0].min():.6g}: '+str(ex))
    U,A,m,T,net,lw,sw,tr,gr,pe,pmr,re,ir,iw,ip,cs=ans;merge(convstats,cs);remain-=h;substeps+=1;olr+=lw;asr+=sw;e_budget+=net;massres=max(massres,abs(W@(A[:,:,0].sum(axis=1)+m)-TOTAL));inertres=max(inertres,abs(W@A[:,:,1].sum(axis=1)-inert));energyres=max(energyres,abs(W@(U+A[:,:,2].sum(axis=1))-E0-net));phaseE=max(phaseE,pe);phaseM=max(phaseM,pmr);transferres=max(transferres,tr);transfergross=max(transfergross,gr);radres=max(radres,re);interface_res=max(interface_res,ir);interface_work+=iw;interface_phi+=ip
    ss,Ta,*_=vars(A,gamma);minC=min(minC,float(A[:,:,0].min()));minI=min(minI,float(A[:,:,1].min()));minAir=min(minAir,float(Ta.min()));maxAir=max(maxAir,float(Ta.max()));minT=min(minT,float(T.min()))
   s,Ta,ps,pi,pc,pu,xnc,xcol=vars(A,gamma);h,_,_,_,_,_=geometry(A,gamma);EF=xnc/.043;EFcol=xcol/.043;dep=q70.tf(.957*ps)-q70.tf(pc);tf=q70.tf(pc);frost=m>1
   if np.any(frost):maxFrostResidual=max(maxFrostResidual,float(np.max(abs(T[frost]-tf[frost]))))
   # Surface-only condensation is a LIMITED model. Actual air colder than its
   # base frost point is an unsupported possible cloud/snow case, not corrected.
   deficitL=Ta[:,0]-tf;deficitU=Ta[:,1]-q70.tf(pu);diagLowerSuper+=int(np.sum(deficitL<0));diagUpperSuper+=int(np.sum(deficitU<0));diagCellsteps+=n;minLowerDep=min(minLowerDep,float(deficitL.min()));minUpperDep=min(minUpperDep,float(deficitU.min()))
   last.append(np.r_[end[j],A[:,0,0],A[:,0,1],A[:,1,0],A[:,1,1],m,T,Ta[:,0],Ta[:,1],ps,pc,pu,EF[:,0],EF[:,1],EFcol,dep,h,deficitL,deficitU,olr/dt,asr/dt])
   if (j+1)%128==0:
    snap=dict(year=year+1,Ls=float(end[j]),macroIndex=j,dt=float(dt),U=U.tolist(),A=A.tolist(),frost=m.tolist(),T=T.tolist(),C=C.tolist(),gamma=gamma,W=W.tolist(),lat=lat.tolist(),acceptedSubsteps=substeps,retries=retr,massClosureKgM2=massres,inertClosureKgM2=inertres,energyClosureJm2=energyres,energyCumulativeRelative=float(abs(W@(U+A[:,:,2].sum(axis=1))-initial-e_budget)/max(1,abs(initial),abs(e_budget))),convectiveStats=convstats)
    (P/'checkpoint-state.json').write_text(json.dumps(snap,indent=2,allow_nan=False))
    yy=np.asarray(last);np.savez_compressed(P/'checkpoint-series.npz',Ls=yy[:,0],columns=yy)
    print('checkpoint',year+1,j+1,'Ls',float(end[j]),'substeps',substeps,'retries',retr,flush=True)
  yearEnd.append(dict(year=year+1,deltaC=float(np.max(abs(A[:,:,0]-st[0][:,:,0]))),deltaI=float(np.max(abs(A[:,:,1]-st[0][:,:,1]))),deltaIce=float(np.max(abs(m-st[1]))),deltaT=float(np.max(abs(T-st[2])))))
 Y=np.asarray(last);ix=np.argsort(Y[:,0]);Y=Y[ix];ls=Y[:,0];cl,il,cu,iu,Frost,Ts,Tl,Tu,Pt,Pc,Pu,EFl,EFu,EFcol,Dep,Z,DL,DU=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)];caps=np.column_stack((Frost[:,lat>0]@W[lat>0],Frost[:,lat<0]@W[lat<0]))*AREA/1e15;globP=Pt@W
 def interp(x,val):return np.interp(x,ls,val,period=360.)
 peaks=[]
 for k in (0,1):j=int(np.argmax(caps[:,k]));peaks.append(dict(massE15=float(caps[j,k]),Ls=float(ls[j])))
 # Match Piqueux 10-degree latitude and approximate Ls bin centers; only ice-bearing days count.
 checks=[]
 for lat0,ls0,obs in [(85,215,8.7),(75,235,8.5),(65,245,8.3),(55,265,8.0),(-85,90,6.5),(-75,80,6.5),(-65,110,6.5),(-55,100,8.)]:
  j=int(np.argmin(abs(lat-lat0)));sel=abs((ls-ls0+180)%360-180)<=5.;sel&=Frost[:,j]>1
  checks.append(dict(lat=float(lat[j]),LsCenter=ls0,nearSurfaceObservationApprox=obs,icySamples=int(sel.sum()),surfaceEF=float(np.mean(EFl[sel,j])) if sel.any() else None,columnEF=float(np.mean(EFcol[sel,j])) if sel.any() else None,upperEF=float(np.mean(EFu[sel,j])) if sel.any() else None,depK=float(np.mean(Dep[sel,j])) if sel.any() else None,interfaceHeightM=float(np.mean(Z[sel,j])) if sel.any() else None))
 # Polar aggregated column NC from summed actual moles (not arithmetic mean of EF).
 def polar_column(north,ls0):
  latlo=np.asarray([v['lo'] for v in F['grid']]);lathi=np.asarray([v['hi'] for v in F['grid']]);a0,b0=(75,90) if north else (-90,-75);ov=np.maximum(0,(np.sin(np.deg2rad(np.minimum(lathi,b0)))-np.sin(np.deg2rad(np.maximum(latlo,a0))))/2);sel=abs((ls-ls0+180)%360-180)<=5;cc=(cl+cu)@ov;ii=(il+iu)@ov;ef=gamma*ii/(cc+gamma*ii)/.043;return float(np.mean(ef[sel]))
 stats=[]
 for name,mask in [('north',lat>=50),('south',lat<=-50)]:
  ice=Frost[:,mask]>1;wt=np.broadcast_to(W[mask],ice.shape)[ice];e=EFl[:,mask][ice];col=EFcol[:,mask][ice];dep=Dep[:,mask][ice];z=Z[:,mask][ice]
  def q95(v):
   o=np.argsort(v);return float(np.interp(.95,np.cumsum(wt[o])/wt.sum(),v[o]))
  stats.append(dict(pole=name,samples=len(e),surfacePeakEF=float(e.max()) if len(e) else None,surface95=q95(e) if len(e) else None,columnPeakEF=float(col.max()) if len(e) else None,column95=q95(col) if len(e) else None,depMaxK=float(dep.max()) if len(e) else None,dep95K=q95(dep) if len(e) else None,height95M=q95(z) if len(e) else None,maxSurfaceMinusColumn=float(np.max(e-col)) if len(e) else None,pairedWithinNorthConstraint=float(wt[(e>=6)&(e<=9)&(col>=1)&(col<=2)&(z<2000)].sum()/wt.sum()) if len(e) else None))
 # Q75 holdout same source/pressure bins, global mass pressure is not station pressure.
 raw=(D/'Q-10/carbon/vl_avep.dat').read_text().splitlines();pressure=[]
 for site in ('VL2','VL1'):
  ob=[];pred=[];bins=[]
  for k in range(36):
   aa=[]
   for line in raw:
    v=line.split()
    if len(v)>=17 and v[0]==site and int(v[1])==2 and v[16]=='BB' and 0<=float(v[15])<=.001 and float(v[4])>0 and int(float(v[2])//10)==k:aa.append(float(v[4]))
   if len(aa)>=3:ob.append(np.median(aa));pred.append(np.median(globP[(ls//10)==k]));bins.append(k*10+5)
  ob=np.asarray(ob);pred=np.asarray(pred);pressure.append(dict(site=site,bins=len(bins),observedRange=float(np.ptp(ob)/ob.mean()),modeledRange=float(np.ptp(pred)/pred.mean()),obMinLs=bins[int(ob.argmin())],modelMinLs=bins[int(pred.argmin())],normalizedRMSE=float(np.sqrt(np.mean((ob/ob.mean()-pred/pred.mean())**2)))))
 result=dict(convection=convection,convectiveStats=convstats,n=n,stepsPerYear=steps,years=years,lowerReferenceMassFraction=f,bulkVerticalHours=bulk_hours,mixVerticalHours=mix_hours,northMixHours=north_mix_hours,kbulk=kbulk,ktracer=ktracer,phase=phase,substeps=substeps,retries=retr,massClosureKgM2=massres,inertClosureKgM2=inertres,energyClosureJm2=energyres,energyCumulativeRelative=abs(W@(U+A[:,:,2].sum(axis=1))-initial-e_budget)/max(1,abs(initial),abs(e_budget)),phaseEnergyClosureJm2=phaseE,phaseMassClosureKgM2=phaseM,transportRelativeClosure=transferres,transportGrossFraction=transfergross,interfaceLedgerJm2=interface_res,interfaceWorkJm2=interface_work,interfaceMassPotentialJm2=interface_phi,radiationClosureWm2=radres,minCO2GasKgM2=minC,minInertKgM2=minI,minAirK=minAir,maxAirK=maxAir,minSurfaceK=minT,frostResidualK=maxFrostResidual,gasSurfaceBelowFrostFraction=diagLowerSuper/diagCellsteps,gasUpperBelowBaseFrostFraction=diagUpperSuper/diagCellsteps,worstLowerGasFrostDeficitK=minLowerDep,worstUpperGasFrostDeficitK=minUpperDep,yearEnd=yearEnd,capPeaks=peaks,GRSatObservedPhaseE15=dict(north=float(interp(337.5,caps[:,0])),south=float(interp(142.5,caps[:,1]))),pressureScores=pressure,globalPressureRangePa=[float(globP.min()),float(globP.max())],OLRannualWm2=float(Y[:,-2].mean()),ASRannualWm2=float(Y[:,-1].mean()),surfaceAndColumn=stats,MCSphaseChecks=checks,GRScolumnN270=polar_column(True,270),GRScolumnS90=polar_column(False,90))
 return result,(ls,Y,caps,globP)

def main():
 force=q70.forcing(18,1374);rows=[];cases=[dict(bulk_hours=6.,mix_hours=None)]
 for cfg in cases:
  t=time.process_time()
  try:
   r,data=run(**cfg,forcing_input=force);r['status']='pass';r['CPU']=time.process_time()-t;rows.append(r);print(cfg,r['capPeaks'],r['surfaceAndColumn'],r['convectiveStats'],flush=True)
   if cfg['mix_hours'] is None:path=P/'adjusted-series.npz';np.savez_compressed(path,Ls=data[0],columns=data[1],capE15=data[2],globalPressurePa=data[3])
  except (RuntimeError,ValueError,FloatingPointError) as ex:
   r=dict(**cfg,status='fail closed',reason=str(ex),CPU=time.process_time()-t);rows.append(r);print(cfg,r,flush=True)
  (P/'results.json').write_text(json.dumps(dict(sourceSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),runs=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
