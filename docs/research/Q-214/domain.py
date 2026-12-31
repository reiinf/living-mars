"""Model applicability limits, not an external heat source or altered methane/air stock."""
from experiment import *
import math,inspect
from scipy.optimize import brentq
from scipy.special import erfcinv

def main():
 x,state,src=opening(4);Q,S,TD,y,T=state;d,w,E=map(float,y);V=x['V'];TM=q182.TM;HI=q182.v.HI;LO=q182.v.LO
 def xvap(T,f):
  e,va,i,l,void=q182.at(T,d,w,V,f);pv=va*q182.RV*T/void;pd=d*q182.R*T/void
  return pv/(pd+pv),e,void,pv,pd
 limit=.02;guardTemp=brentq(lambda t:xvap(t,0.)[0]-limit,260.,TM,xtol=1e-10)
 voidMin=V-w/q182.RI;pvTM=q182.sat(TM,'ice');lowerTM=pvTM/(pvTM+d*q182.R*TM/voidMin)
 # Positive condensed liquid requires saturated vapor. For T>=TM void>=V-W/rho_ice;
 # thus p_d <= dRT/voidMin, and xvap >= (p_sat(T)/T)/(p_sat(T)/T+dR/voidMin).
 # Murphy-Koop liquid fit derivative of ln(p_sat/T), conservative analytic bound
 # for T in [TM,HI] using independent signs, tanh >= tanh at TM and <=1.
 aMin=53.878-1331.22/TM-9.44523*math.log(HI)+.014025*TM
 dAMin=1331.22/HI**2-9.44523/TM+.014025
 zMin=math.tanh(.0415*(TM-218.8))
 derivativeLower=6763.22/HI**2-4.210/TM+.000367+.0415*(1-zMin*zMin)*min(0.,aMin)+min(0.,dAMin)-1/TM
 assert derivativeLower>0. and lowerTM>limit
 assert q182.RL>q182.RI and voidMin>0
 rows=[]
 for T in (guardTemp-.01,guardTemp+.01,TM):
  xx,en,void,pv,pd=xvap(T,0.);trial=np.array([d,w,en]);old=trial.copy();failure=None
  try:answer=q182.phase(trial,V);assert T<guardTemp
  except ValueError as ex:failure=str(ex);assert T>guardTemp and 'dilute gas path' in failure;answer=None
  assert np.array_equal(old,trial)
  rows.append(dict(T=T,xvap=xx,enthalpyJm2=en,decode=answer.tolist()if answer is not None else None,rejected=failure))
 mixtures=[]
 for f in (0.,.5,1.):
  xx,en,void,pv,pd=xvap(TM,f);trial=np.array([d,w,en]);old=trial.copy()
  try:q182.phase(trial,V)
  except ValueError as ex:assert 'dilute gas path' in str(ex);why=str(ex)
  else:raise AssertionError('unsupported mixture accepted')
  assert np.array_equal(old,trial);mixtures.append(dict(f=f,xvap=xx,energyJm2=en,void=void,rejected=why,pvPa=pv,pdPa=pd))
 # Current sealed Q182 microstep invokes a cold-only surface inversion.
 # Verify encoded equation source and evaluate exact opening F with partial phase enthalpy.
 code=inspect.getsource(q182.step);assert "surface=lambda E:brentq(lambda t:CS*t+F*hc(t,'ice')-E,v.LO,TM,xtol=1e-10)" in code
 F=float(S[0,0]);assert F>0
 ice=q182.CS*TM+F*q182.hc(TM,'ice');liquid=q182.CS*TM+F*q182.hc(TM,'liquid');assert liquid>ice
 surface=[]
 for frac in [0.,.5,1.]:
  ent=ice+frac*(liquid-ice);why=None
  try:t=brentq(lambda t:q182.CS*t+F*q182.hc(t,'ice')-ent,LO,TM,xtol=1e-10);assert frac==0. and t==TM
  except ValueError as ex:assert frac>0.;why=str(ex);t=None
  surface.append(dict(liquidFraction=frac,stockKgM2=F,energyJm2=ent,rootK=t,rejected=why,upperResidualJm2=ice-ent))
 # Q194 ideal half-space diagnostic: conditional scale, never a forecast of finite source response.
 alpha=src['lambdaSoil']/1.008e6;depth=[]
 for idx in (0,2,4):
  _,_,s=opening(idx);z=s['depthCenter'];depth.append(dict(index=idx,depthM=z,t10Sols=z*z/(4*alpha*erfcinv(.1)**2)/SOL,t50Sols=z*z/(4*alpha*erfcinv(.5)**2)/SOL))
 rr=dict(scope='proof for this fixed sealed pure-water pocket only; no universal Mars constraint, no change to guard',initialDryKgM2=d,initialTotalWaterKgM2=w,voidM3M2=V,minVoidM3M2=voidMin,guardTempK=guardTemp,guardVapourMoleFraction=limit,TMK=TM,HI=HI,minimumLiquidVapourMoleFraction=lowerTM,logSaturationDensityDerivativeLowerPerK=derivativeLower,minimumDryMassForThresholdAtTMKgM2=pvTM*(1-limit)/limit*voidMin/(q182.R*TM),coldRootControls=rows,mixtureControls=mixtures,surfaceColdInversionControls=surface,alphaM2s=alpha,depthDiagnostics=depth)
 (P/'domain.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print(json.dumps(rr,indent=2,allow_nan=False))
if __name__=='__main__':main()
