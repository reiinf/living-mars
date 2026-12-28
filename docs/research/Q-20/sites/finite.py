#!/usr/bin/env python3
"""Independent finite-receiver stand: limit and slow approach at fixed P, no external H2O."""
from pathlib import Path
import math,json,sys
# Match VIII thermodynamic convention, not a new Mars vapor-pressure measurement
RV=461.5; MW=.01801528; LS=2.834 # J/(kg K), kg/mol, MJ/kg
REF_P=611.657; REF_T=273.16
def sat(T):
 if not math.isfinite(T) or T<=0:raise ValueError('T')
 return REF_P*math.exp(1e6*LS/RV*(1/REF_T-1/T))
def partial(P,v,b):return P*v/(b+v)
def bisect01(fn,lo,hi):
 if fn(lo)>0 or fn(hi)<0:raise ValueError('unbracketed')
 for _ in range(90):
  mid=(lo+hi)/2
  if fn(mid)>=0:hi=mid
  else:lo=mid
 return (hi+lo)/2

def parcel(P,T,ice,v,n,C,limitT,D,L,seconds=86400):
 # Includes explicit no-ice/no-vap controls. Do not silently extrapolate to warm brine.
 if not all(map(math.isfinite,(P,T,ice,v,n,C,limitT,D,L,seconds))) or not(P>0 and T>0 and n>0 and C>0 and L>0 and D>=0 and seconds>=0 and min(ice,v)>=0):raise ValueError('invalid')
 b=MW*n; eqP=sat(T);p0=partial(P,v,b)
 if eqP>=P or T>=limitT:return None
 me=b*eqP/(P-eqP)
 iso=max(-v,min(ice,me-v));bal=lambda x:partial(P,max(0.,v+x),b)-sat(T-LS*x/C)
 # Realizable bracket is between nothing and isothermal transfer. At fixed P in a finite parcel,
 # sublimation cools the surface, and deposition warms it; both move the equilibrium back.
 # Restrict to the cold branch; if energy release would enter the melt range, there is no pure-ice answer.
 if T-LS*iso/C>=limitT or T-LS*iso/C<=0:
  if iso>0:lo=0.;hi=min(iso,(T-1.)*C/LS)
  else:lo=max(iso,(T-limitT+1e-8)*C/LS);hi=0.
  if lo>hi or bal(lo)*bal(hi)>0:return None
 else:lo,hi=sorted((0.,iso))
 if bal(lo)>=0:ad=lo
 elif bal(hi)<=0:ad=hi
 else:ad=bisect01(bal,lo,hi)
 if D==0 or seconds==0 or me==v or iso==0: moved=0.
 else:
  # m(t)=v+(me-v)f; P_v=P*m/(b+m). Integrate dm/dt=(D/L)*(p_eq-p_v)/(RV*T)
  # exactly; equilibrium numerical cutoff is below 2.3e-16 relative.
  k=D/L*(P-eqP)/(RV*T)
  def dt(f):return (-(b+me)*math.log1p(-f)-(me-v)*f)/k
  fmax=min(1.,iso/(me-v));top=min(fmax,1.-2**-52)
  f=fmax if seconds>=dt(top) else bisect01(lambda f:dt(f)-seconds,0.,top)
  moved=(me-v)*f
 terminal_ice=ice-ad;terminal_v=v+ad;Tf=T-LS*ad/C
 return {'initial_pV_Pa':p0,'initial_pIce_Pa':eqP,'isothermalEquilibriumTransfer_kg_m2':iso,
         'noBoundaryHeatEquilibriumTransfer_kg_m2':ad,'noBoundaryHeatFinal_T_K':Tf,
         'adiabaticMassError_kg_m2':abs((terminal_ice+terminal_v)-(ice+v)),
         'adiabaticEnthalpyError_MJ_m2':abs(C*(Tf-T)+LS*ad),
         'isothermalTransferAfterInterval_kg_m2':moved,'isothermalHeatRequired_MJ_m2':LS*moved,
         'terminal_pV_pIceResidual_Pa':partial(P,terminal_v,b)-sat(Tf)}
def run(viii):
 out={'schema':'q20-site-finite-bracket-v1','pressureConvention':'Prescribed total local P as in VIII; finite dry moles, variable volume. This is diagnostic enthalpy bookkeeping, not a constant-volume Mars vessel.',
      'scope':'Three finite 1-m² columns, independent fixed-age experiments, not integrated in time or shared with the global ledger. Transfer positive=ice to gas. Never use as a second exchange pathway in VIII.',
      'saturation':'VIII constant-latent ice Clausius–Clapeyron: 611.657 Pa at 273.16 K; L_s=2.834 MJ/kg, R_v=461.5 J kg^-1 K^-1. NOT field data.',
      'geometry':'For geometry SENSITIVITY ONLY: constant illustrative D=1e-4 m²/s; planar layer thickness 2, 5, 20 cm; closed finite, isothermal ideal carrier, negligible storage in layer, no external water and no advection. No measured local D/L,Tfront. Number after 86400 s is not a forecast.',
      'temperatureSensitivity':'Paired independent what-ifs shift the assumed bulk/front reference by ±3 K before each endpoint test. Not extra heat supplied to VIII. Above documented melt onset or with pre-existing brine, pure-ice diagnostic returns unavailable.',
      'rows':[]}
 for s in viii['sites']:
  p=s['profile'];rows=[]
  for r in s['snapshots']:
   z={'age':r['age'],'referenceIce_kg_m2':r['ice'],'referenceVapor_kg_m2':r['vapor'],'referenceLiquid_kg_m2':r['liquid'],'adoptedSiteFlux_kg_m2_s':None};rows.append(z)
   if r['liquid']>0 or r['ice']<=0: z['status']='not pure ice; skip';continue
   def do(delta,D,L):
    return parcel(r['localP_Pa'],r['ground_T_K']+delta,r['ice'],r['vapor'],p['dryGasMolM2'],p['heatCapacityMJ'],r['meltOnset_K'],D,L)
   a=do(0.,1e-4,.05)
   if a is None:z['status']='outside cold two-phase branch';continue
   assert abs(a['initial_pV_Pa']-r['pH2O_Pa'])<1e-8
   z.update(status='hypothetical transfer only',finite=a,sealedFlux=do(0.,0.,.05)['isothermalTransferAfterInterval_kg_m2'],layers_m={'0.02':do(0.,1e-4,.02)['isothermalTransferAfterInterval_kg_m2'],'0.05':a['isothermalTransferAfterInterval_kg_m2'],'0.20':do(0.,1e-4,.2)['isothermalTransferAfterInterval_kg_m2']},
       temperatureSensitivity_kg_m2={str(int(dt)):None if (v:=do(dt,1e-4,.05)) is None else v['noBoundaryHeatEquilibriumTransfer_kg_m2'] for dt in [-3,0,3]})
  out['rows'].append({'id':s['id'],'snapshots':rows})
 return out
if __name__=='__main__':
 v=json.loads(Path(sys.argv[1]).read_text());Path(sys.argv[2]).write_text(json.dumps(run(v),indent=2,allow_nan=False)+'\n')
