"""Finite seasonal CO2 complementarity on actual Q11 latitude/solar/MOLA input.
One globally mixed air temperature and local effective annual substrate slabs;
no live IX change and no claim that this simplification is a Mars GCM.
"""
import numpy as np,json,subprocess,hashlib,time
from pathlib import Path
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent;ROOT=D.parent.parent
G=3.71;R=3389500.;AREA=4*np.pi*R**2;SIG=5.670374419e-8;CP=735.;TR=150.;RT=8.31446261815324/.0440095;TT=216.592;PT=517950.;CO2TOTAL=2.83e16/AREA

def log_sat(T):
 u=1-T/TT;f=-14.740846*u+2.4327015*u**1.9-5.3061778*u**2.9
 return np.log(PT)+TT/T*f

def derivatives(T):
 u=1-T/TT;f=-14.740846*u+2.4327015*u**1.9-5.3061778*u**2.9
 fp=-14.740846+2.4327015*1.9*u**.9-5.3061778*2.9*u**1.9
 fpp=2.4327015*1.9*.9*u**(-.1)-5.3061778*2.9*1.9*u**.9
 return -TT/T**2*f-fp/T,RT*T/TT*fpp

def latent(T):return RT*T*T*derivatives(T)[0]
def hs(T,variable=True):return CP*(T-TR)-(latent(T) if variable else 590000.)
def hg(T):return CP*(T-TR)
TGRID=np.linspace(85.,216.58,20000);LOGGRID=log_sat(TGRID)
def tf(p):
 p=np.asarray(p);logp=np.log(p)
 if np.any(~np.isfinite(logp)) or np.any(logp<log_sat(85.)) or np.any(logp>log_sat(200.)):raise ValueError('outside 85–200 K idealized caloric frost domain')
 T=np.interp(logp,LOGGRID,TGRID)
 T=T-(log_sat(T)-logp)/derivatives(T)[0]
 if np.max(abs(log_sat(T)-logp))>1e-10:raise ArithmeticError('sublimation inversion residual')
 return T

def forcing(n,steps):
 return json.loads(subprocess.check_output(['node',str(P/'forcing.mjs'),str(n),str(steps)]))

def atmos_p(gas,b,n):
 # b,n are inert total weight and CO2-equivalent molar weight, both Pa.
 q=G*gas;return q+b,(q+b)*q/(q+n)

def root_project(U,m,Ta,C,W,pf,b,n,total,variable=True):
 # Each cell with frost: T=Tf(p_local), m>=0. Bare surface: m=0,T>=Tf.
 # U is the post-radiation surface energy, phase changes exchange gas enthalpy hg(Ta).
 # A single scalar atmospheric bank root simultaneously closes every cell.
 h=hg(Ta)
 def calc(gas):
  _,pc=atmos_p(gas,b,n);T=tf(pc*pf);den=h-hs(T,variable)
  if np.any(den<=0):raise ValueError('phase enthalpy ordering invalid')
  raw=(C*(T-TR)-U+m*h)/den
  new=np.maximum(0.,raw)
  return gas+W@new-total,T,new
 # Find positive lower limit corresponding to minimum valid saturation pressure.
 pmin=np.exp(log_sat(85.))/np.min(pf)*1.000001;lo=2*pmin*n/(np.sqrt((b-pmin)**2+4*pmin*n)+(b-pmin))/G
 if calc(lo)[0]>0:raise ValueError('finite CO2 bank exhausted outside 85K calibration domain')
 hi=total
 if calc(hi)[0]<0:raise ValueError('finite stock complementarity bracket')
 gas=hi if calc(hi)[0]==0 else brentq(lambda x:calc(x)[0],lo,hi,xtol=1e-12,rtol=1e-14)
 rr,T,new=calc(gas)
 dm=new-m;nextU=U+dm*h;T=np.where(new>0,T,TR+nextU/C)
 # This complementarity only operates in real sublimation branch; no fake frost or mass correction.
 if np.min(T)<=0 or not np.isfinite(T).all():raise ValueError('invalid surface temperature')
 res=float(np.max(abs(nextU-(C*(T-TR)+new*np.where(new>0,hs(np.minimum(T,200.),variable),0.)))))
 return gas,T,new,dm,rr,res

def run(n=36,steps=1374,years=3,H=.1,variable=True,alpha_scale=1.,frost_eps='proxy',phase=True,stock=CO2TOTAL,forcing_input=None):
 t0=time.process_time();F=forcing_input or forcing(n,steps);W=np.array([i['w'] for i in F['grid']]);lat=np.array([i['lat'] for i in F['grid']]);pf=np.array([i['pFactor'] for i in F['grid']]);b,nin=(100*F['noncondensables'][k] for k in ('b','n'));dt=F['dtSeconds'];a=np.asarray(F['normal']);end=np.asarray(F['end']);assert abs(np.sum(W)-1)<1e-12 and abs(W@pf-1)<1e-12
 C=np.full(len(W),250*np.sqrt(F['yearDays']*86400/np.pi));T=np.full(len(W),195.);m=np.zeros(len(W));gas=stock;Ta=195.
 U=C*(T-TR);Ea=(gas+b/G)*hg(Ta);E0=W@U+Ea;budget=0.;massres=0.;energyres=0.;phase_res=0.;frostres=0.;minGas=gas;minTemp=Ta;maxSolar=float(np.max(abs(a[:,2:]@W-a[:,1]/4)));last=[];yearlast=[]
 alb_b=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);alb_i=np.where(lat>0,.39,.51);eps_i=np.where(lat>0,.84,.87) if frost_eps=='proxy' else np.full(len(W),float(frost_eps));eps_b=.96
 for year in range(years):
  year_start=(T.copy(),m.copy(),gas,Ta);yearlast=[]
  for j,solar in enumerate(a[:,2:]):
   _,pc=atmos_p(gas,b,nin);pm=pc/100
   tau=.004*(600 if pm<6 else pc)**.4551*(pm/6 if pm<6 else 1);alpha=2*(1-1/(1+.75*tau))*alpha_scale
   if not 0<=alpha<=1:raise ValueError('atmospheric gray absorptance outside domain')
   frac=m/(1+m);alb=alb_b+frac*(alb_i-alb_b);eps=eps_b+frac*(eps_i-eps_b);ASR=(1-alb)*solar
   sw_air=.08*ASR;sw_surface=ASR-sw_air;LW=eps*SIG*T**4;dn=alpha*SIG*Ta**4;refl=(1-eps)*dn;olr=(1-alpha)*(LW+refl)+dn
   sensible=H*(Ta-T);surf=sw_surface+eps*dn-LW+sensible;air=sw_air+alpha*(LW+refl)-2*dn-sensible
   before=W@U+Ea;Ustar=U+dt*surf;Eastar=Ea+dt*(W@air);Ta=TR+Eastar/(CP*(gas+b/G));
   if phase:
    gas2,T2,m2,dm,rr,er=root_project(Ustar,m,Ta,C,W,pf,b,nin,stock,variable)
    U=Ustar+dm*hg(Ta);Ea=Eastar-(W@dm)*hg(Ta);gas,T,m=gas2,T2,m2
    phase_res=max(phase_res,er);_,pc2=atmos_p(gas,b,nin);Tf=tf(pc2*pf);frostres=max(frostres,float(np.max(np.where(m>0,abs(T-Tf),np.maximum(0,Tf-T)))))
   else:U=Ustar;Ea=Eastar;T=TR+U/C
   Ta=TR+Ea/(CP*(gas+b/G));net=dt*(W@(ASR-olr));budget+=net;energyres=max(energyres,abs((W@U+Ea)-before-net));massres=max(massres,abs(gas+W@m-stock));minGas=min(minGas,gas);minTemp=min(minTemp,float(T.min()),Ta)
   if not np.all(np.isfinite(T)) or minTemp<80 or np.max(T)>400:raise ValueError('outside simple thermal domain')
   yearlast.append([end[j],gas,*m,*T,Ta,float(W@olr),float(W@ASR)])
  delta=max(np.max(abs(T-year_start[0])),abs(Ta-year_start[3]));last.append(dict(year=year+1,end_temperature_deltaK=float(delta),ice_end_deltaKgM2=float(np.max(abs(m-year_start[1]))),gas_end_deltaKgM2=float(gas-year_start[2])))
 # Held-out scores are computed after runs; no fit or parameter selection.
 y=np.asarray(yearlast);ls=y[:,0];ix=np.argsort(ls);ls=ls[ix];y=y[ix];ice=y[:,2:2+len(W)];temp=y[:,2+len(W):2+2*len(W)];gas=y[:,1];pp=np.array([atmos_p(x,b,nin)[0] for x in gas]);caps=np.column_stack((ice[:,lat>0]@W[lat>0],ice[:,lat<0]@W[lat<0]))*AREA/1e15
 def interp(x,val):return np.interp(x,ls,val,period=360.)
 peak=[]
 for k in range(2):
  j=int(np.argmax(caps[:,k]));peak.append(dict(massE15=float(caps[j,k]),Ls=float(ls[j]),meanDensityKgM2=float(caps[j,k]*1e15/(AREA/2))))
 reg=(lat>=-60)&(lat<-50);regional=ice[:,reg]@W[reg]/W[reg].sum();band=[]
 for x in (135,145):
  j0=int(np.argmin(abs((ls-x+180)%360-180)));dayindex=ix[j0];mask=(np.arange(len(ls))-dayindex+len(ls)//2)%len(ls)-len(ls)//2;sel=abs(mask[ix])<10*86400/dt;band.append(float(np.mean(regional[sel])))
 grid=np.arange(360);amps=lambda v:[float(np.hypot(np.mean(interp(grid,v)*np.cos(grid*k*np.pi/180))*2,np.mean(interp(grid,v)*np.sin(grid*k*np.pi/180))*2)) for k in (1,2,3,4)]
 raw=(D/'Q-10/carbon/vl_avep.dat').read_text().splitlines();pressure=[]
 for site,year in [('VL2',2),('VL1',2)]:
  ob=[];pred=[];bins=[]
  for k in range(36):
   a0=[]
   for line in raw:
    s=line.split()
    if len(s)>=17 and s[0]==site and int(s[1])==year and s[16]=='BB' and 0<=float(s[15])<=.001 and float(s[4])>0 and int(float(s[2])//10)==k:a0.append(float(s[4]))
   if len(a0)>=3:ob.append(np.median(a0));pred.append(float(np.median(pp[(ls//10)==k])));bins.append(10*k+5)
  ob=np.asarray(ob);pred=np.asarray(pred);rank=np.argmin(pred);pressure.append(dict(site=site,year=year,bins=len(bins),observedRelativeRange=float(np.ptp(ob)/np.mean(ob)),modeledRelativeRange=float(np.ptp(pred)/np.mean(pred)),observedMinLs=bins[int(np.argmin(ob))],modeledMinLs=bins[int(rank)],normalizedRMSE=float(np.sqrt(np.mean((ob/ob.mean()-pred/pred.mean())**2)))))
 # Q30 observed Manhattan brightness near 145 K at Ls193; daily zonal T not exact local radiance.
 points=[dict(Ls=x,Tkelvin=[float(interp(x,temp[:,i])) for i in (0,1)],iceKgM2=[float(interp(x,ice[:,i])) for i in (0,1)]) for x in (193,245,257)]
 results=dict(grid=len(W),stepsPerYear=steps,years=years,H=H,variableLatent=variable,alphaScale=alpha_scale,frostEps=frost_eps,phase=phase,stockKgM2=stock,CPU=time.process_time()-t0,solarClosureWm2=maxSolar,yearEnd=last,energyClosureJm2=energyres,energyCumulativeRelative=abs(W@U+Ea-E0-budget)/max(1,abs(E0),abs(budget)),massClosureKgM2=massres,phaseLocalEnergyClosureJm2=phase_res,frostComplementarityK=frostres,minGasKgM2=minGas,minTemperatureK=minTemp,capPeaks=peak,GRSatObservedPhaseE15=dict(north=float(interp(337.5,caps[:,0])),south=float(interp(142.5,caps[:,1]))),HENDsouth50_60_at135_145=band,gravityHarmonicsE15=dict(north=amps(caps[:,0]),south=amps(caps[:,1]),globalAir=amps((gas+b/G)*AREA/1e15)),pressure=pressure,globalPressureRangePa=[float(pp.min()),float(pp.max())],OLRannualWm2=float(np.mean(y[:,-2])),ASRannualWm2=float(np.mean(y[:,-1])),Q30polar=points)
 return results,(ls,y,caps,pp)

def main():
 # Predeclared conditions based on independent literature, not tuned to GRS/HEND/Viking.
 force=forcing(36,1374);rows=[];cases=[dict(),dict(H=0.),dict(alpha_scale=.5),dict(frost_eps=.95),dict(variable=False),dict(phase=False),dict(steps=2748)]
 for cfg in cases:
  r,data=run(**cfg,forcing_input=force if cfg.get('steps',1374)==1374 else None);rows.append(r);print(cfg,r['capPeaks'],r['globalPressureRangePa'],r['OLRannualWm2'],r['energyClosureJm2'],flush=True)
  if not cfg:
   ls,y,caps,pp=data;np.savez_compressed(P/'nominal-series.npz',Ls=ls,columns=y,capE15=caps,globalPressurePa=pp)
 source=[P/'model.py',P/'forcing.mjs',D/'Q-11/energy/thermal.mjs',D/'Q-11/carbon/twolayer.mjs',D/'Q-10/carbon/vl_avep.dat',ROOT/'assets/mola-height.bin']
 (P/'results.json').write_text(json.dumps(dict(sourceSha={str(s.relative_to(ROOT)):hashlib.sha256(s.read_bytes()).hexdigest() for s in source},constants=dict(g=G,R=R,cp=CP,co2TotalKg=CO2TOTAL*AREA),latentComparison=[dict(T=x,L=float(latent(np.asarray(x))),cpSolid=float(CP-derivatives(np.asarray(x))[1])) for x in (130,140,145,150,155,160,170)],runs=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
