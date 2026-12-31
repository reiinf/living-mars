"""Observational constraints and diagnostic necessary bounds on actual Q105
archived states. Bounds do not alter any simulation inventory."""
from pathlib import Path
import numpy as np,json,hashlib
import model as q
m=q.m;P=q.P;D=q.D;W=q.W;lat=q.lat;g=q.g;G=q.G;AREA=q.AREA;Y=q.Y;END=q.END;N=q.N
obs=json.loads((D/'Q-81/observations.json').read_text());o=json.loads((D/'Q-70/observations.json').read_text())
cl,il,cu,iu,frost,Tg,Tl,Tu,Ps,Pc,Pu,EFl,EFu,EFc,dep,z,DL,DU=[Y[:,1+N*i:1+N*(i+1)] for i in range(18)]
cap=np.column_stack((frost[:,lat>0]@W[lat>0],frost[:,lat<0]@W[lat<0]))*AREA/1e15
Pg=Ps@W;Cgas=(cl+cu)@W;Ig=(il+iu)@W;assert np.max(abs(Pg-G*(Cgas+Ig)))<1e-10
def interp(L,arr):return np.interp(L,END,arr,period=360)
# Point phase cap constraints: assume opposite hemisphere remains ACTUAL,
# excess solid returns to atmospheric overburden and no other reservoirs.
capRows=[]
for side,L,val,err,source in [(0,337.5,3.48,.17,'Kelly GRS N'),(1,142.5,6.1,.25,'Kelly GRS S yearA'),(1,142.5,5.8,.30,'Kelly GRS S yearB'),(1,160.,6.6,.6,'Litvak HEND S peak')]:
 model=interp(L,cap[:,side]);p=interp(L,Pg);bounds=[val-err,val+err];excess=[model-bounds[1],model-bounds[0]]
 capRows.append(dict(label=source,Ls=L,hemisphere=['N','S'][side],observedMassE15=val,reportedErrorE15=err,actualMassE15=model,minimumExcessE15=excess[0],maximumExcessE15=excess[1],actualPressurePa=p,ifReturnedToAtmospherePressurePa=[p+G*e*1e15/AREA for e in excess],minimumExtraGasWeightPa=G*excess[0]*1e15/AREA,oppositeCapE15=interp(L,cap[:,1-side])))
# Direct raw Viking independent parse; only local observed normalized variation.
raw=(D/'Q-10/carbon/vl_avep.dat').read_text().splitlines();pressure=[]
for site in ('VL2','VL1'):
 rows=[]
 for k in range(36):
  vals=[]
  for line in raw:
   a=line.split()
   if len(a)>=17 and a[0]==site and int(a[1])==2 and a[16]=='BB' and 0<=float(a[15])<=.001 and float(a[4])>0 and int(float(a[2])//10)==k:vals.append(float(a[4]))
  if len(vals)>=3:rows.append([k*10+5,len(vals),float(np.median(vals)),float(np.median(Pg[(END//10)==k]))])
 r=np.array(rows);meas=r[:,2];sim=r[:,3]
 pressure.append(dict(site=site,bins=rows,observedRange=float(np.ptp(meas)/meas.mean()),actualGlobalSampledRange=float(np.ptp(sim)/sim.mean()),obMinLs=float(r[meas.argmin(),0]),modelMinLs=float(r[sim.argmin(),0]),normalizedRMSE=float(np.sqrt(np.mean((meas/meas.mean()-sim/sim.mean())**2)))))
# MGS radio tracking uniform Ls harmonic independent comparison, as Q10 source.
L=np.arange(360.);air=Cgas*AREA/1e15
def amps(a):return [float(abs(np.sum(interp(L,a)*np.exp(1j*L*np.pi/180*n))/180))for n in range(1,5)]
grav=dict(observed=o['gravity'],model=dict(north=amps(cap[:,0]),south=amps(cap[:,1]),globalAir=amps(air)))
# Exact archived constraints at actual MCS 10degree Ls/latitude and support frost>1 kg/m2.
# Required lower-layer R,T for a target NC *mole fraction*, with ACTUAL
# lower/upper total masses, actual total NC and actual total air sensible H.
# Not an applied redistribution. For coexistence at surface equilibrium frost Tg,
# derive energy threshold assuming near-ground gas temperature equals target frost T.
def bounds_at(target,ix,sel):
 sl=(cl+il)[sel,ix];su=(cu+iu)[sel,ix];It=(il+iu)[sel,ix];Tl0=Tl[sel,ix];Tu0=Tu[sel,ix];Ps0=Ps[sel,ix]
 X=.043*target;il_req=sl*X/(g-(g-1)*X);iu_req=It-il_req;valid=(iu_req>=0)&(iu_req<=su)
 # No artificial species redistribution; evaluate necessary feasibility only.
 Rl=m.q70.RT*(1+(g-1)*il_req/sl);Ru=m.q70.RT*(1+(g-1)*iu_req/su);ratio=Rl/Ru
 Tf=m.q70.tf(Ps0*(1-X));S=sl*Tl0+su*Tu0
 # Neutrality Rl*Tl <= Ru*Tu, weighted energy SlTl+SuTu fixed.
 Tlim=S/(sl+su*ratio);TlimU=ratio*Tlim
 need=m.CP*(Tf*(sl+su*ratio)-S)
 # Additional required NC in lower layer at unchanged masses.
 add=il_req-il[sel,ix];height=Rl*Tf/m.G*np.log((sl+su)/su)
 # Alternate conditional route: remove ONLY lower gas CO2 until target mole
 # fraction, keep NC/upper fixed, settle to existing surface frost. This does
 # not maintain reference lower mass or local atmospheric pressure; the cap
 # mass rises, the local gas weight falls. Not a simulated phase projection.
 lowerCO2Target=g*il[sel,ix]*(1-X)/X
 condOnly=np.maximum(0.,cl[sel,ix]-lowerCO2Target)
 condOnlyT=m.q70.tf((Ps0-G*condOnly)*(1-X))
 latentRelease=condOnly*m.q70.latent(condOnlyT)

 def summary(a):
  if not np.any(valid):return None
  x=a[valid];return dict(min=float(x.min()),median=float(np.median(x)),max=float(x.max()))
 return dict(targetEF=target,rows=len(sl),feasibleSpecies=int(valid.sum()),columnEFwithin1to2=int(np.sum((EFc[sel,ix]>=1)&(EFc[sel,ix]<=2))),targetLowerNCAdditionKgM2=summary(add),requiredTuOverTl=summary(ratio),targetSaturationGroundT=summary(Tf),targetHeightM=summary(height),maxStableLowerTAtFixedAirH=summary(Tlim),neutralUpperTAtFixedAirH=summary(TlimU),actualLowerTMinusStableLimit=summary(Tl0-Tlim),actualUpperTMinusNeededAtTargetTg=summary(Tu0-ratio*Tf),minimumExtraAirHAtGasEqualsTargetTgJm2=summary(need),rowsExtraAirHPositive=int(np.sum(valid&(need>0))),rowsTargetFrostWarmerThanStableLimit=int(np.sum(valid&(Tf>Tlim))),rowsTargetHeightBelow2km=int(np.sum(valid&(height<2000))),actualConditionalStableAtSameT=int(np.sum(valid&(Rl*Tl0<=Ru*Tu0))),condensationOnlyLowerCO2ToFrostKgM2=summary(condOnly),condensationOnlyPressureLossPa=summary(G*condOnly),condensationOnlyLatentReleaseJm2=summary(latentRelease))
mcs=[]
for v in obs['Piqueux2023']['northNearSurface10deg']:
 la,L,target=v['latCenter'],v['LsCenter'],v['peakEF'];ix=int(np.argmin(abs(lat-la)));sel=(abs((END-L+180)%360-180)<=5)&(frost[:,ix]>1)
 mcs.append(dict(lat=la,Ls=L,rows=int(sel.sum()),targetApprox=target,actualSurfaceEF=dict(min=float(EFl[sel,ix].min()),mean=float(EFl[sel,ix].mean()),max=float(EFl[sel,ix].max())),actualColumnEF=dict(min=float(EFc[sel,ix].min()),mean=float(EFc[sel,ix].mean()),max=float(EFc[sel,ix].max())),actualFrostMean=float(frost[sel,ix].mean()),bound=[bounds_at(x,ix,sel)for x in (6.,target,9.)]))
# Area-integrated NC column diagnostic is not GRS Ar species measurement.
def polar_col(a,b,L):
 lo=np.asarray([v['lo']for v in q.F['grid']]);hi=np.asarray([v['hi']for v in q.F['grid']]);ov=np.maximum(0,(np.sin(np.deg2rad(np.minimum(hi,b)))-np.sin(np.deg2rad(np.maximum(lo,a))))/2);sel=abs((END-L+180)%360-180)<=5;cc=(cl+cu)@ov;ii=(il+iu)@ov;ef=g*ii/(cc+g*ii)/.043
 return dict(latRange=[a,b],Ls=L,actualNCmolarEF=float(np.mean(ef[sel])),range=[float(ef[sel].min()),float(ef[sel].max())],rows=int(sel.sum()))
columns=[polar_col(75,90,270),polar_col(-90,-75,90)]
# Conditional upper supersaturation is a geometry diagnostic rather than new solid inventory.
# Pressure-coordinate isothermal layer: gas mass above/below given pressure proportional to p.
# Evaluate only supported 85..200K, warm rows safely below saturation only if Pu < psat(200).
def upper_bounds():
 T=Tu;lim=m.q70.log_sat(np.clip(T,85,200));ps=np.exp(lim);supported=(T>=85)&(T<=200);bad=(~supported)&~((T>200)&(Pu<np.exp(m.q70.log_sat(200))))
 assert not np.any(bad);fraction=np.where(supported,np.maximum(0.,1-ps/Pu),0.)
 super_initial_c=cu*fraction
 # Two conditional endpoints if kept at *same* temperature:
 # (i) new upper overburden only remaining gas after solids settled to ground,
 # (ii) exact original total overburden if solids remain suspended.
 p=ps/G;b=iu-p;dis=np.sqrt(b*b+4*p*g*iu)
 goal=np.where(b>=0,2*p*g*iu/(dis+b),.5*(dis-b))
 settled=np.where(supported,np.maximum(0,cu-goal),0.)
 totUpper=(cu+iu)*G;x=np.minimum(np.nextafter(1.,0.),ps/totUpper)
 retained=np.where(supported,np.maximum(0,cu-g*iu*x/(1-x)),0.)
 # Latent release if same T were maintained; no external heat is actually provided.
 heat=retained*m.q70.latent(np.clip(T,85,200))
 assert np.min(settled)>=0 and np.min(retained)>=0 and np.max(retained-cu)<1e-10
 rows=[]
 for j in np.argsort((retained@W)*AREA/1e15)[-5:][::-1]:
  rows.append(dict(Ls=float(END[j]),areaWithUpperSupersat=float((fraction[j]>0)@W),gasInSupersatPressurePortionE15=float((super_initial_c[j]@W)*AREA/1e15),isothermalSettledTargetE15=float((settled[j]@W)*AREA/1e15),isothermalSuspendedTargetE15=float((retained[j]@W)*AREA/1e15),isothermalSuspendedLatentReleaseMeanJm2=float(heat[j]@W),maxBaseDeficitK=float(np.min(DU[j]))))
 capPh=[]
 for L in (337.5,142.5,160.,270.,90.):
  j=q.find(L);capPh.append(dict(Ls=float(END[j]),modelTargetLs=L,isothermalSettledTargetE15=float((settled[j]@W)*AREA/1e15),isothermalSuspendedTargetE15=float((retained[j]@W)*AREA/1e15),isothermalSuspendedLatentReleaseMeanJm2=float(heat[j]@W),areaWithUpperSupersat=float((fraction[j]>0)@W)))
 # Store full raw annual diagnostic array, compact (<800k compressed each).
 path=P/'upper-bounds.npz';np.savez_compressed(path,Ls=END,fraction=fraction,superInitialCO2=super_initial_c,settled=settled,suspended=retained,heat=heat);assert path.stat().st_size<800000
 return dict(supersatRows=int(np.sum(fraction>0)),rows=int(fraction.size),areaWeightedTimeFraction=float(np.mean((fraction>0)@W)),maxLayerPressureFraction=float(fraction.max()),maxInitialCO2InSupersatPartE15=float((super_initial_c@W).max()*AREA/1e15),maxIsothermalSettledTargetE15=float((settled@W).max()*AREA/1e15),maxIsothermalSuspendedTargetE15=float((retained@W).max()*AREA/1e15),extremeRows=rows,capAndColumnWindows=capPh,rawSha=q.sha(path))
out=dict(sourceArchiveSha=q.sha(D/'Q-105/season-series-manifest.json'),sourceObservations=[q.sha(D/'Q-81/observations.json'),q.sha(D/'Q-70/observations.json')],capMassPressureConstraint=capRows,viking=pressure,gravity=grav,nearSurfaceNCBounds=mcs,NCSpeciesColumn=columns,upperPhaseDiagnostics=upper_bounds())
(P/'bounds.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('wrote bounds',len(mcs),len(capRows),out['upperPhaseDiagnostics']['supersatRows'])
