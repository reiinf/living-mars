"""Independent actual-series density-interface and omitted atmosphere-phase diagnostic.
Not a convective adjustment, cloud forecast or post hoc state correction.
"""
from pathlib import Path
import sys,importlib.util,json,hashlib
import numpy as np
P=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q87_diag_model',P/'model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);q70=m.q70

def diagnostics(data,n,forcing):
 ls,Y,caps,globP=data;W=np.array([v['w'] for v in forcing['grid']]);lat=np.array([v['lat'] for v in forcing['grid']]);gamma=forcing['noncondensables']['n']/forcing['noncondensables']['b'];cl,il,cu,iu,Frost,Ts,Tl,Tu,Pt,Pc,Pu,EFl,EFu,EFcol,Dep,Z,DL,DU=[Y[:,1+n*j:1+n*(j+1)] for j in range(18)];sl=cl+il;su=cu+iu;Rlo=q70.RT*(cl+gamma*il)/sl;Rup=q70.RT*(cu+gamma*iu)/su;pi=m.G*su;rhoL=pi/(Rlo*Tl);rhoU=pi/(Rup*Tu);lightBelow=1-rhoL/rhoU>2e-13
 # At same interface pressure, lower lighter than upper indicates unstable
 # density jump if these idealized uniform layers were directly adjacent.
 # No claim about actual Richardson number or vertical motion.
 xco2l=cl/(cl+gamma*il);xco2u=cu/(cu+gamma*iu)
 # If T>200K, p_sat at 200K already far exceeds actual layer CO2 pressure;
 # no need to evaluate unsupported warmer correlation. Cold 80–85K: record unsupported.
 satL=np.exp(q70.log_sat(np.minimum(np.maximum(Tl,85.),200.)));satU=np.exp(q70.log_sat(np.minimum(np.maximum(Tu,85.),200.)));psatTotalL=satL/xco2l;psatTotalU=satU/xco2u
 fracL=np.maximum(0,(Pt-np.maximum(pi,psatTotalL))/(Pt-pi));fracU=np.maximum(0,(pi-psatTotalU)/pi)
 results=[]
 for name,mask in [('north',lat>=50),('south',lat<=-50)]:
  ice=Frost[:,mask]>1;wt=np.broadcast_to(W[mask],ice.shape)[ice];e=EFl[:,mask][ice];col=EFcol[:,mask][ice];z=Z[:,mask][ice];inv=lightBelow[:,mask][ice];l=fracL[:,mask][ice];u=fracU[:,mask][ice];lr=(rhoL/rhoU)[:,mask][ice]
  matched=(e>=6)&(e<=9)&(col>=1)&(col<=2)&(z<2000);den=wt.sum();d={}
  if len(wt):d=dict(pole=name,samples=len(e),weightedUnstableJump=float(wt[inv].sum()/den),densityRatioMin=float(lr.min()),densityRatioMax=float(lr.max()),weightedLowerPotentialSupersatMassFraction=float(wt@l/den),weightedUpperPotentialSupersatMassFraction=float(wt@u/den),pairedNorthConstraintFraction=float(wt[matched].sum()/den),pairedAndUnstableFraction=float(wt[matched&inv].sum()/den),pairedAndStableFraction=float(wt[matched&~inv].sum()/den))
  else:d=dict(pole=name,samples=0)
  results.append(d)
 # Mass-weighted lower/upper supersat fraction over all latitude/time (not a
 # condensate stock: actual microphysics, precipitation and clouds absent).
 totalMass=sl+su;weightedPotential=((sl*fracL+su*fracU)@W)/(totalMass@W)
 return dict(provenance='conditional isothermal two-layer pressure-coordinate diagnostic only',globalPotentialSupersaturatedGasMassFractionMean=float(np.mean(weightedPotential)),globalPotentialSupersaturatedGasMassFractionMax=float(np.max(weightedPotential)),below85AirCount=int(np.count_nonzero((Tl<85)|(Tu<85))),regions=results)

def geometry_only():
 gamma=1.332;xl=.344;xu=.043;# Rmix/R_CO2 = 1/(xCO2+(xNC/gamma))
 ratio=(1-xu+xu/gamma)/(1-xl+xl/gamma);Tupper=150.;TlowerRequired=Tupper/ratio
 return dict(surfaceEF=8.,upperEF=1.,RlowerOverRupper=ratio,equalInterfacePressure=True,upperT=150.,lowerTAtNeutralDensity=TlowerRequired,requiredInversionKelvin=Tupper-TlowerRequired,note='Prescribed composition sanity only; not initial condition, no convective adjustment or measured inversion.')
if __name__=='__main__':
 if (P/'adjusted-series-manifest.json').exists():
  p=load=None;s=importlib.util.spec_from_file_location('q87_pack',P/'pack_series.py');p=importlib.util.module_from_spec(s);s.loader.exec_module(p);data=p.verify();arrays=(data['Ls'],data['columns'],data['capE15'],data['globalPressurePa'])
 else:
  a=np.load(P/'adjusted-series.npz');arrays=tuple(a[k] for k in ('Ls','columns','capE15','globalPressurePa'))
 out=dict(geometryOnly=geometry_only(),adjusted=diagnostics(arrays,18,q70.forcing(18,1374)));(P/'diagnostics.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
