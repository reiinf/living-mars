"""Finite local CO2 and inert columns on exact Q70 forcing/enthalpy, research only.
Conditional diffusion of normalized column stocks on a latitude finite-volume grid.
No external pressure target, no atmosphere rescaling, no live IX code.
"""
from pathlib import Path
import sys,hashlib,json,time,importlib.util
import numpy as np
from scipy.linalg import expm
P=Path(__file__).resolve().parent;D=P.parent;ROOT=D.parent.parent
spec=importlib.util.spec_from_file_location('q75_q70',D/'Q-70/model.py');q70=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q70;spec.loader.exec_module(q70)
G,R,AREA,SIG,CP,TR=(getattr(q70,k) for k in ('G','R','AREA','SIG','CP','TR'))
TOTAL=q70.CO2TOTAL

def pressure(c,i,gamma):
 c,i=np.broadcast_arrays(c,i)
 if np.any(~np.isfinite(c+i)) or np.any(c<0) or np.any(i<0):raise ValueError('invalid atmospheric constituent')
 tot=G*(c+i);pc=np.divide(tot*c,c+gamma*i,out=np.zeros_like(tot),where=c+gamma*i>0.)
 return tot,pc

def local_project(U,c,i,m,Ta,C,gamma):
 """Finite per-cell CO2 complementarity; inert never created or condensed.
 Air sensible h_g(Ta) is transferred exactly with dm, previous local Ta is
 unchanged by phase-only transfer. Return local thermal state and ledger.
 """
 U,c,i,m,Ta,C=np.broadcast_arrays(U,c,i,m,Ta,C);total=c+m;hg=q70.hg(Ta)
 if np.any(~np.isfinite(U+c+i+m+Ta+C)) or np.any(c<0)|np.any(i<0)|np.any(m<0)|np.any(C<=0):raise ValueError('invalid local phase stock')
 newc=c.copy();newm=m.copy();T=np.empty_like(U);active=total>0
 T[~active]=TR+U[~active]/C[~active]
 if np.any(active):
  U0,c0,i0,m0,Ta0,C0,h0,tot=(a[active] for a in (U,c,i,m,Ta,C,hg,total))
  def evaluate(gas):
   _,pc=pressure(gas,i0,gamma);tf=q70.tf(pc);hs=q70.hs(tf);den=h0-hs
   if np.any(den<=0):raise ValueError('phase enthalpy order')
   trial=(C0*(tf-TR)-U0+m0*h0)/den;mass=np.maximum(trial,0.)
   # dln(pc)/dc = 1/(c+i)+1/c−1/(c+γi) (all positive c).
   dT=(1/(gas+i0)+1/gas-1/(gas+gamma*i0))/q70.derivatives(tf)[0]
   dhs=CP-q70.derivatives(tf)[1];der=1+np.where(trial>0,(C0+mass*dhs)*dT/den,0.)
   return gas+mass-tot,tf,mass,der
  hi=tot.copy();fhi,thi,mhi,_=evaluate(hi);bare=mhi==0
  # Lower gas limit is the positive root of p_CO2(c,i)=p_sat(85K)*(1+ε).
  pmin=np.exp(q70.log_sat(85.))*1.00001/G;b=i0-pmin;disc=np.sqrt(b*b+4*pmin*gamma*i0)
  lo=np.where(b>=0,np.divide(2*pmin*gamma*i0,disc+b,out=np.zeros_like(b),where=disc+b>0),.5*(disc-b))
  if np.any(lo>hi):raise ValueError('positive local CO2 stock below supported frost-pressure domain')
  # In pure CO2 the formula gives pmin exactly; no artificial molecule added.
  flo,*_=evaluate(lo)
  if np.any((flo>0)&~bare):raise ValueError('finite local CO2 donor exhausted outside 85K caloric domain')
  # Safeguarded vector Newton about actual old gas, exactly converged roots freeze.
  gas=np.where(bare,hi,np.minimum(hi,np.maximum(lo,c0)));tol=32*np.finfo(float).eps*np.maximum(1,tot)
  for _ in range(12):
   residual,tf,mass,der=evaluate(gas);done=abs(residual)<=tol
   if np.all(done):break
   hi=np.where((residual>0)&~done,gas,hi);lo=np.where((residual<0)&~done,gas,lo);trial=gas-residual/der
   trial=np.where((trial>lo)&(trial<hi),trial,.5*(lo+hi));gas=np.where(done,gas,trial)
  for _ in range(50):
   residual,tf,mass,der=evaluate(gas);done=abs(residual)<=tol
   if np.all(done):break
   hi=np.where((residual>0)&~done,gas,hi);lo=np.where((residual<0)&~done,gas,lo);gas=np.where(done,gas,.5*(lo+hi))
  residual,tf,mass,_=evaluate(gas)
  if np.max(abs(residual)/np.maximum(1,tot))>1e-12:raise ValueError('local finite phase root residual')
  # Store the exact dependent inventory, not a rescaled state. Root already
  # validated its implied ice mass; conservative c+m partition is algebraic.
  conserved_mass=tot-gas
  if np.any(conserved_mass<0) or np.max(abs(conserved_mass-mass)/np.maximum(1,tot))>1e-12:raise ArithmeticError('dependent phase ledger mismatch')
  newc[active]=gas;newm[active]=conserved_mass;T[active]=np.where(conserved_mass>0,tf,TR+(U0+(conserved_mass-m0)*h0)/C0)
 dm=newm-m;nextU=U+dm*hg
 # Evaluate solid enthalpy only at actually icy nodes; do not extend EOS to bare hot cells.
 expected=C*(T-TR);frost=newm>0
 if np.any(frost):expected[frost]+=newm[frost]*q70.hs(T[frost])
 err=float(np.max(abs(expected-nextU)));mr=float(np.max(abs(newc+newm-total)))
 if np.any(T<80.) or np.any(T>400.) or np.any(~np.isfinite(T)):raise ValueError('local surface outside conditional thermal range')
 return nextU,newc,newm,T,dm,err,mr

class Exchange:
 """Conservative effective diffusion of normalized local column σ/pFactor.
 Matrix acts on extensive area-weighted masses and enthalpy; no projection.
 Positive matrix via generator uniformization and scaling/squaring.
 """
 def __init__(self,grid,kappa):
  self.W=np.array([v['w'] for v in grid]);self.pf=np.array([v['pFactor'] for v in grid]);self.a=self.W*self.pf
  self.kappa=float(kappa);n=len(grid);self.L=np.zeros((n,n));self.cache={}
  if not np.isfinite(kappa) or kappa<0:raise ValueError('conditional diffusion must be finite nonnegative')
  ctr=np.array([.5*(v['u']+v['v']) for v in grid]);x=np.array([v['v'] for v in grid[:-1]])
  K=kappa/R**2*(1-x*x)/(2*np.diff(ctr));j=np.arange(n-1)
  self.L[j,j]-=K/self.a[j];self.L[j+1,j]+=K/self.a[j];self.L[j,j+1]+=K/self.a[j+1];self.L[j+1,j+1]-=K/self.a[j+1]
 def matrix(self,dt):
  if dt<0 or not np.isfinite(dt):raise ValueError('exchange dt')
  if dt in self.cache:return self.cache[dt]
  n=len(self.a);I=np.eye(n);lam=float(np.max(-np.diag(self.L)))
  if lam==0 or dt==0:M=I
  else:
   # Uniformization of a birth-death Markov generator, stochastic positivity.
   # Repeated squaring keeps the exact semigroup (up to roundoff/truncated tail).
   S=I+self.L/lam;power=max(0,int(np.ceil(np.log2(lam*dt/.5))));mu=lam*dt/(2**power)
   if np.min(S)<0:raise ArithmeticError('negative exchange generator')
   term=np.exp(-mu);M=term*I;A=I
   for k in range(1,25):
    term*=mu/k;A=A@S;M+=term*A
   for _ in range(power):M=M@M
   # Enforce reversible pair coefficients at arithmetic precision; no state
   # rescaling. Off-diagonal area transfers B_ij=B_ji, self-retained fraction
   # is 1 minus outgoing. This removes cancellation/column-sum roundoff
   # from uniformization and gives an explicit finite donor transfer map.
   B=M*self.a[None,:];B=.5*(B+B.T);np.fill_diagonal(B,0.)
   M=B/self.a[None,:];retained=1-M.sum(axis=0)
   if np.any(retained<0):raise ArithmeticError('exchange gross donor')
   np.fill_diagonal(M,retained)
  if np.min(M)<0 or np.max(abs(M.sum(axis=0)-1))>2e-12 or np.max(abs(M@self.a-self.a))>2e-13:raise ArithmeticError('nonconservative exchange transition')
  self.cache[dt]=M;return M
 def transfer(self,c,i,E,dt):
  # Same matrix for both species AND energy. This is bidirectional donor
  # exchange; individual transfer energies follow actual donor T.
  old=self.W[:,None]*np.column_stack((c,i,E));M=self.matrix(dt);new=M@old
  scale=np.sum(abs(old),axis=0);err=float(np.max(abs(np.sum(new,axis=0)-np.sum(old,axis=0))/np.maximum(1,scale)))
  if np.any(new[:,:2]<0):raise ArithmeticError('negative transported inventory')
  return *(new/self.W[:,None]).T,err

def run(kappa=1e7,steps=1374,years=3,n=36,H=.1,forcing_input=None,phase=True):
 F=forcing_input or q70.forcing(n,steps);W=np.array([v['w'] for v in F['grid']]);pf=np.array([v['pFactor'] for v in F['grid']]);lat=np.array([v['lat'] for v in F['grid']]);a=np.asarray(F['normal']);end=np.asarray(F['end']);dt=F['dtSeconds'];inert=100*F['noncondensables']['b']/G;gamma=F['noncondensables']['n']/F['noncondensables']['b'];mix=Exchange(F['grid'],kappa)
 # Exactly same finite CO2/inert as Q70, now assigned among local cells once.
 c=TOTAL*pf;i=inert*pf;m=np.zeros_like(c);Ta=np.full_like(c,195.);T=np.full_like(c,195.);C=np.full_like(c,250*np.sqrt(F['yearDays']*86400/np.pi));U=C*(T-TR);E=(c+i)*q70.hg(Ta);initial= W@(U+E)
 alb_b=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);alb_i=np.where(lat>0,.39,.51);eps_i=np.where(lat>0,.84,.87);eps_b=.96
 budget=0.;massres=0.;inertres=0.;energyres=0.;phase_res=0.;phase_M=0.;mix_res=0.;frostres=0.;retries=0;substeps=0;min_c=float(c.min());min_i=float(i.min());min_Ta=float(Ta.min());max_Ta=float(Ta.max());min_T=float(T.min());yearend=[];last=[];peakEF=0.;peakDep=0.
 def apply_phase(U,c,i,m,E):
  Ta=TR+E/(CP*(c+i));
  if np.any(Ta<80.) or np.any(Ta>400.) or not np.isfinite(Ta).all():raise ValueError('air outside conditional thermal domain')
  if not phase:return U,c,m,TR+U/C,E,0.,0.
  un,cn,mn,Tn,dm,er,mr=local_project(U,c,i,m,Ta,C,gamma);en=E-dm*q70.hg(Ta)
  return un,cn,mn,Tn,en,er,mr
 def one(U,c,i,m,T,E,h,solar):
  # Conservative half-exchange with phase restoration at new local partial pressure.
  c,i,E,me1=mix.transfer(c,i,E,h/2)
  U,c,m,T,E,pe1,pm1=apply_phase(U,c,i,m,E)
  Ta=TR+E/(CP*(c+i));pcglob=pressure(np.array(W@c),np.array(W@i),gamma)[1];pm=pcglob/100
  tau=.004*(600 if pm<6 else pcglob)**.4551*(pm/6 if pm<6 else 1);alpha=2*(1-1/(1+.75*tau))
  if not 0<=alpha<=1:raise ValueError('gray absorptance outside domain')
  frac=m/(1+m);alb=alb_b+frac*(alb_i-alb_b);eps=eps_b+frac*(eps_i-eps_b);ASR=(1-alb)*solar
  sw_air=.08*ASR;sw_surface=ASR-sw_air;LW=eps*SIG*T**4;dn=alpha*SIG*Ta**4;refl=(1-eps)*dn;olr=(1-alpha)*(LW+refl)+dn;sensible=H*(Ta-T);surf=sw_surface+eps*dn-LW+sensible;air=sw_air+alpha*(LW+refl)-2*dn-sensible
  # Debit an actual radiative/sensible energy budget; never clamp T.
  if np.any(abs(h*air/(CP*(c+i)))>25):raise ValueError('air explicit radiation step too large')
  U,c,m,T,E,pe2,pm2=apply_phase(U+h*surf,c,i,m,E+h*air)
  c,i,E,me2=mix.transfer(c,i,E,h/2)
  U,c,m,T,E,pe3,pm3=apply_phase(U,c,i,m,E)
  Ta=TR+E/(CP*(c+i));
  if np.any(~np.isfinite(Ta)) or np.any(Ta<80.) or np.any(Ta>400.) or np.any(T<80.) or np.any(T>400.):raise ValueError('thermal domain')
  return U,c,i,m,T,E,h*(W@(ASR-olr)),h*(W@olr),h*(W@ASR),max(me1,me2),max(pe1,pe2,pe3),max(pm1,pm2,pm3)
 for year in range(years):
  start=[v.copy() for v in (c,i,m,T,E)];last=[]
  for j,solar in enumerate(a[:,2:]):
   remain=dt;olr=asr=0.
   while remain>1e-7:
    h=remain;before=W@(U+E)
    while True:
     try:ans=one(U,c,i,m,T,E,h,solar);break
     except (ValueError,FloatingPointError) as err:
      h*=.5;retries+=1
      if h<.01:raise RuntimeError(f'finite local thermal/phase guard failed at year {year+1}, Ls {end[j]:.6g}, minimum gas {c.min():.6g} kg/m2; '+str(err))
    U,c,i,m,T,E,net,lw,sw,me,pe,pmr=ans;remain-=h;substeps+=1;olr+=lw;asr+=sw;budget+=net;mix_res=max(mix_res,me);phase_res=max(phase_res,pe);phase_M=max(phase_M,pmr);energyres=max(energyres,abs((W@(U+E))-before-net));massres=max(massres,abs(W@(c+m)-TOTAL));inertres=max(inertres,abs(W@i-inert));Ta=TR+E/(CP*(c+i));min_c=min(min_c,float(c.min()));min_i=min(min_i,float(i.min()));min_T=min(min_T,float(T.min()));min_Ta=min(min_Ta,float(Ta.min()));max_Ta=max(max_Ta,float(Ta.max()))
   ptotal,pc=pressure(c,i,gamma);mean_ncg=gamma*(W@i)/(W@c+gamma*(W@i));xnc=gamma*i/(c+gamma*i);EF=xnc/mean_ncg;dep=q70.tf(ptotal*(1-mean_ncg))-q70.tf(pc);ice=m>1.
   if np.any(ice):peakEF=max(peakEF,float(EF[ice].max()));peakDep=max(peakDep,float(dep[ice].max()));frostres=max(frostres,float(np.max(abs(T[ice]-q70.tf(pc[ice])))))
   last.append(np.r_[end[j],c,i,m,T,Ta,ptotal,pc,EF,dep,olr/dt,asr/dt])
  yearend.append(dict(year=year+1,deltaC=float(np.max(abs(c-start[0]))),deltaI=float(np.max(abs(i-start[1]))),deltaIce=float(np.max(abs(m-start[2]))),deltaT=float(np.max(abs(T-start[3])))))
 Y=np.asarray(last);ix=np.argsort(Y[:,0]);Y=Y[ix];ls=Y[:,0];n=len(W);Cgas,Ig,Frost,Ts,Tas,Pt,Pc,EF,Dep=[Y[:,1+n*j:1+n*(j+1)] for j in range(9)];caps=np.column_stack((Frost[:,lat>0]@W[lat>0],Frost[:,lat<0]@W[lat<0]))*AREA/1e15;globP=Pt@W
 def interp(x,val):return np.interp(x,ls,val,period=360.)
 peak=[]
 for k in (0,1):j=int(np.argmax(caps[:,k]));peak.append(dict(massE15=float(caps[j,k]),Ls=float(ls[j])))
 # Also compute fixed-composition EMARS/WRF-like reference from source Eq.4,
 # x_CO2(ref)=.957; local total p is still our own column, not their model.
 EFfixed=gamma*Ig/(Cgas+gamma*Ig)/.043;Depfixed=q70.tf(.957*Pt)-q70.tf(Pc)
 # Area-time conditional diagnostic only over icy high-latitudes in the observed 60–87° domain.
 obs=[]
 for name,mask in [('north',(lat>=60)&(lat<=87)),('south',(lat<=-60)&(lat>=-87))]:
  icy=(Frost[:,mask]>1);ef=EF[:,mask][icy];dep=Dep[:,mask][icy];ef0=EFfixed[:,mask][icy];dep0=Depfixed[:,mask][icy];weights=np.broadcast_to(W[mask],icy.shape)[icy];totalw=weights.sum()
  def weighted_q(a,pct):
   order=np.argsort(a);return float(np.interp(pct,np.cumsum(weights[order])/totalw,a[order]))
  obs.append(dict(pole=name,samples=len(ef),EFmax=float(ef.max()) if len(ef) else None,EFweighted95=weighted_q(ef,.95) if len(ef) else None,depressionMaxK=float(dep.max()) if len(dep) else None,depressionWeighted95K=weighted_q(dep,.95) if len(dep) else None,weightedWithin0to4=float(weights[(dep>=0)&(dep<=4)].sum()/totalw) if len(dep) else None,weightedAbove4=float(weights[dep>4].sum()/totalw) if len(dep) else None,EFfixedMax=float(ef0.max()) if len(ef0) else None,EFfixedWeighted95=weighted_q(ef0,.95) if len(ef0) else None,depressionFixedMaxK=float(dep0.max()) if len(dep0) else None,depressionFixedWeighted95K=weighted_q(dep0,.95) if len(dep0) else None))
 # Same observation phase windows/quality as Q70, global pressure normalized (not station local).
 raw=(D/'Q-10/carbon/vl_avep.dat').read_text().splitlines();pressureScores=[]
 for site,year in [('VL2',2),('VL1',2)]:
  b=[];pobs=[];pmod=[]
  for k in range(36):
   ob=[]
   for line in raw:
    v=line.split()
    if len(v)>=17 and v[0]==site and int(v[1])==year and v[16]=='BB' and 0<=float(v[15])<=.001 and float(v[4])>0 and int(float(v[2])//10)==k:ob.append(float(v[4]))
   if len(ob)>=3:b.append(k*10+5);pobs.append(np.median(ob));pmod.append(np.median(globP[(ls//10)==k]))
  pobs=np.asarray(pobs);pmod=np.asarray(pmod);pressureScores.append(dict(site=site,bins=len(b),observedRange=float(np.ptp(pobs)/pobs.mean()),modeledRange=float(np.ptp(pmod)/pmod.mean()),obMinLs=b[int(pobs.argmin())],modelMinLs=b[int(pmod.argmin())],normalizedRMSE=float(np.sqrt(np.mean((pobs/pobs.mean()-pmod/pmod.mean())**2)))))
 reg=(lat>=-60)&(lat<-50);regional=Frost[:,reg]@W[reg]/W[reg].sum();band=[]
 for x in (135,145):
  j0=int(np.argmin(abs((ls-x+180)%360-180)));dayindex=ix[j0];mask=(np.arange(len(ls))-dayindex+len(ls)//2)%len(ls)-len(ls)//2;sel=abs(mask[ix])<10*86400/dt;band.append(float(np.mean(regional[sel])))
 grid=np.arange(360);amps=lambda v:[float(np.hypot(np.mean(interp(grid,v)*np.cos(grid*k*np.pi/180))*2,np.mean(interp(grid,v)*np.sin(grid*k*np.pi/180))*2)) for k in (1,2,3,4)]
 result=dict(kappa=kappa,stepsPerYear=steps,years=years,phase=phase,grid=n,H=H,substrate='Q70 same effective annual slab',coupling='conditional local diffusivity on sigma/pFactor and energy, same global-alpha Q70 radiation',yearEnd=yearend,substeps=substeps,retries=retries,massClosureKgM2=massres,inertClosureKgM2=inertres,energyClosureJm2=energyres,energyCumulativeRelative=abs(W@(U+E)-initial-budget)/max(1,abs(initial),abs(budget)),phaseEnergyClosureJm2=phase_res,phaseMassClosureKgM2=phase_M,exchangeRelativeClosure=mix_res,exchangeMinMatrixEntry=float(min(v.min() for v in mix.cache.values())),exchangeMaxColumnSumError=float(max(np.max(abs(v.sum(axis=0)-1)) for v in mix.cache.values())),frostComplementarityK=frostres,minCO2GasKgM2=min_c,minInertKgM2=min_i,minSurfaceK=min_T,minAirK=min_Ta,maxAirK=max_Ta,capPeaks=peak,GRSatObservedPhaseE15=dict(north=float(interp(337.5,caps[:,0])),south=float(interp(142.5,caps[:,1]))),HENDsouth50_60_at135_145=band,globalPressureRangePa=[float(globP.min()),float(globP.max())],pressureScores=pressureScores,gravityHarmonicsE15=dict(globalAir=amps((Cgas+Ig)@W*AREA/1e15),north=amps(caps[:,0]),south=amps(caps[:,1])),observedDomain=obs,allIcyPeakEF=peakEF,allIcyPeakDepressionK=peakDep,OLRannualWm2=float(Y[:,-2].mean()),ASRannualWm2=float(Y[:,-1].mean()))
 return result,(ls,Y,caps,globP)

def main():
 force=q70.forcing(36,1374);rows=[];cases=[dict(kappa=0.),dict(kappa=1e5),dict(kappa=1e6),dict(kappa=1e7),dict(kappa=1e8),dict(kappa=1e9),dict(kappa=1e7,steps=2748),dict(kappa=1e7,phase=False)]
 for cfg in cases:
  t=time.process_time()
  try:
   r,data=run(**cfg,forcing_input=force if cfg.get('steps',1374)==1374 else None);r['status']='pass';r['CPU']=time.process_time()-t;rows.append(r);print(cfg,r['capPeaks'],r['observedDomain'],r['massClosureKgM2'],r['inertClosureKgM2'],flush=True)
   if cfg==dict(kappa=1e7):
    ls,Y,caps,globP=data;np.savez_compressed(P/'nominal-series.npz',Ls=ls,columns=Y,capE15=caps,globalPressurePa=globP)
  except (RuntimeError,ValueError,FloatingPointError) as e:
   r=dict(**cfg,status='fail closed',reason=str(e),CPU=time.process_time()-t);rows.append(r);print(cfg,r,flush=True)
 source=[P/'model.py',D/'Q-70/model.py',D/'Q-70/forcing.mjs',D/'Q-70/results.json',D/'Q-70/observations.json',D/'Q-11/energy/thermal.mjs',ROOT/'assets/mola-height.bin']
 ref=json.loads((D/'Q-70/results.json').read_text())['runs'][0]
 (P/'results.json').write_text(json.dumps(dict(sourceSha={str(s.relative_to(ROOT)):hashlib.sha256(s.read_bytes()).hexdigest() for s in source},wellMixedQ70=ref,runs=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
