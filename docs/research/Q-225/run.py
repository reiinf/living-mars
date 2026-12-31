"""Finite mechanical-boundary and inventory tests on exact previous archives."""
from model import *
import json,hashlib,time

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def readj(path):return json.loads((D/path).read_text())
def pressure_window(d,w,P0):
 """Necessary and sufficient equilibrium temperature window for positive
 pure liquid in the declared isobaric ideal finite system (not persistence
 against running flow). Upper endpoint has zero condensed stock.
 """
 tm=meltT(P0);threshold=p_eq(tm,P0,1.);pv_all=P0*w*RV/(d*R+w*RV)
 if pv_all<=threshold:return dict(P=P0,Tm=tm,allVapourPv=pv_all,requiredPvAtMelt=threshold,liquidWindow=None)
 if pv_all>p_eq(HI,P0,1.):end=HI;capped=True
 else:end=brentq(lambda t:p_eq(t,P0,1.)-pv_all,tm,HI,xtol=1e-12);capped=False
 return dict(P=P0,Tm=tm,allVapourPv=pv_all,requiredPvAtMelt=threshold,liquidWindow=[tm,end],upperCappedByDomain=capped)

def threshold_pressure(d,w):
 # P that yields enough finite water to reach saturation at formal Tm;
 # for any lower boundary total P is insufficient even at Tm. May fall
 # outside supported P envelope, in which case return rigorous lower
 # bound via minimum saturated pressure in whole admissible T,P.
 if not w:return dict(minimumPressure=None,reason='no water')
 pvfrac=w*RV/(d*R+w*RV)
 fn=lambda P0:P0*pvfrac-p_eq(meltT(P0),P0,1.)
 if fn(PMAX)<0:
  lowT=min(meltT(PMIN),meltT(PMAX));lowEs=p_eq(lowT,PMIN,1.);waterMin=d*R/RV*lowEs/(PMAX-lowEs)
  assert w<waterMin
  return dict(minimumPressure=None,reason='no liquid in admitted envelope',minimumPvBound=lowEs,minimumWaterRequiredInEnvelope=waterMin,inventory=w,necessaryPressureLowerBound=lowEs/pvfrac)
 v=brentq(fn,PMIN,PMAX,xtol=1e-10)
 return dict(minimumPressure=v,reason='positive liquid only above threshold; equality means all vapour',inventory=w)

def mixed_actual(row,heat):
 # Q219 opening lower-air state plus its actual surface stock, including
 # nonisothermal phases. Re-express condensed enthalpy at the same actual
 # fixed P; the small pressure-volume term is a reference convention,
 # explicitly disclosed. Initial H/S of the whole finite mixture.
 d,W,F,P0,C=row['d'],row['W'],row['F'],row['P'],row['Cs'];a=row['air'];ss=row['surface'];T=ss['T'] if heat is None else heat
 if heat is not None:i=F if T<TM else 0.;l=F-i
 else:i=ss['I'];l=ss['L']
 gas=fixed(a['T'],d,a['V'],a['I'],a['L'],0.,P0)
 Es=C*T+(i*(old.hc(T,'ice')+(P0-PR)*VI) if i else 0.)+(l*(old.hc(T,'liquid')+(P0-PR)*VL) if l else 0.)
 Ss=C*math.log(T/TM)+(i*q.s_c(T,'ice') if i else 0.)+(l*q.s_c(T,'liquid') if l else 0.)
 return dict(d=d,w=W+F,C=C,P=P0,H=gas['H']+Es,S=gas['S']+Ss,V=gas['V']+i*VI+l*VL,gas=gas,surface=dict(T=T,i=i,l=l,H=Es,S=Ss),openingHeat=Es-(row['E']+(P0-PR)*(ss['I']*VI+ss['L']*VL)))

def main():
 results218=readj('Q-218/results.json');results219=readj('Q-219/results.json')
 r=results218['stock'];direct=results218['isolatedDirectContact'];d,w,V=r['dry'],r['water'],r['V'];source=np.load(D/'Q-208/mineral.npz');yd=source['steps_y'][-1];Ts=source['steps_T'][-1];C=source['cap'];assert np.array_equal(yd[:2],[d,w]);E=float(yd[2]+C@Ts)
 assert E==direct['totalEnergyBefore'] and np.array_equal(Ts,direct['sourceT']) and np.array_equal(C,direct['sourceC_J_m2_K'])
 start=rigid(d,w,sum(C),V,E);assert abs(start['T']-direct['sourceClosingT'])<1e-9
 s0=q.decode(yd,V)['S']+float(C@np.log(Ts/TM));assert start['S']>=s0
 # Two adiabatic, mechanically distinct counterfactual paths from the
 # same finite warm direct-contact bank. No external heat/stock addition.
 ps=(18000.,5000.,1000.,636.,612.,611.8,611.657,600.,300.,100.,50.);release=[]
 for pp in ps:
  for mode in ('reversible','load'):
   a,b=pressure_release(start,pp,mode);release.append(dict(P=pp,state=a,**b))
 transitions=[]
 for mode in ('reversible','load'):
  key='S' if mode=='reversible' else 'H'
  def fn(P0,f):return pt(meltT(P0),d,w,sum(C),P0,f)[key]-(start['S'] if mode=='reversible' else start['U']+P0*V)
  lower,upper=[brentq(lambda p0:fn(p0,f),611.8,612.,xtol=1e-10) for f in (0.,1.)]
  mid=.5*(lower+upper);state,ledger=pressure_release(start,mid,mode)
  assert state['i']>0 and state['l']>0
  transitions.append(dict(mode=mode,liquidAppearsPressure=lower,allCondensateLiquidPressure=upper,midPressure=mid,state=state,ledger=ledger))
 # Independent serial reversible expansion; trapezoid P dV quadrature can
 # be compared to direct endpoint work. Intervals dense enough near the
 # phase change, but no claim of actual time or dynamics. P log grid includes
 # exact final pressure values and the thermal transitions near triple.
 pgrid=np.unique(np.r_[np.geomspace(start['P'],600,241),np.linspace(600,638,161),[636.,611.657,611.8]])[::-1]
 serial=[]
 for pp in pgrid:
  a=isobaric(d,w,sum(C),float(pp),start['S'],'S');serial.append(dict(P=float(pp),U=a['U'],V=a['V'],T=a['T'],v=a['v'],i=a['i'],l=a['l'],S=a['S']))
 pvwork=sum(.5*(a['P']+b['P'])*(b['V']-a['V']) for a,b in zip(serial,serial[1:]));final=serial[-1];res=start['U']-final['U']-pvwork
 # Actual cold pore, pressure change alone isn't a heat source.
 cold=rigid(d,w,0.,V,r['U']);cold_exp=[]
 for pp in (636.,611.657,600.,300.):
  for mode in ('reversible','load'):
   z,diag=pressure_release(cold,pp,mode);cold_exp.append(dict(state=z,**diag))
 # The previously protected low-P surface controls should now be locatable
 # thermodynamically, not just bypass a check. Entire actual Q219 finite
 # air+surface equilibrium at ORIGINAL P, with explicit phase-pressure
 # energy re-expression. Test actual cold and Q219's 280K heldout input.
 chambers=[];windows=[]
 for opening in results219['opening']:
  label=opening['label'];row=opening['chamber'];d1,w1=row['d'],row['W']+row['F'];windows.append(dict(label=label,d=d1,w=w1,threshold=threshold_pressure(d1,w1),rows=[pressure_window(d1,w1,pp)for pp in (600.,611.657,612.,636.,1000.,row['P'],PMAX)]))
  for heat in (None,280.):
   initial=mixed_actual(row,heat);out=isobaric(initial['d'],initial['w'],initial['C'],initial['P'],initial['H'],'H');ds=out['S']-initial['S'];assert ds>=-1e-7
   chambers.append(dict(label=label,controlHeatT=heat,initial=initial,result=out,entropyGain=ds,externalHeatInEquilibration=0.,constantPWork=initial['P']*(out['V']-initial['V'])))
 windows.append(dict(label='Q218 actual pore water and dry gas',d=d,w=w,threshold=threshold_pressure(d,w),rows=[pressure_window(d,w,pp)for pp in (50.,300.,600.,611.657,611.8,612.,636.,1000.,5000.,18000.,PMAX)]))
 # Compare old Q218 directly encoded 24 equilibria: reconstruct either
 # fixed-volume U or pressure H from exact actual partition/mass.
 overlaps=[]
 for ctrl in results218['calorimetryControls']:
  a=ctrl['state'];b=rigid(d,w,0.,V,a['U']);c=isobaric(d,w,0.,b['P'],b['H'],'H');overlaps.append(dict(kind=ctrl['kind'],T=a['T'],legacy=a,newRigid=b,newIsobaric=c))
 # Pure-water primary standard correlation (not a fit to these results).
 refs=[]
 for t in (155.,190.,200.,230.,250.,270.,272.,273.16):
  ref=iapws_ice(t);raw=math.exp(q.log_sat(t,'ice'));refs.append(dict(kind='ice',T=t,referenceP=ref,modelP=raw,relative=(raw/ref-1)))
 for t in (273.16,273.7,275.,280.,290.,300.,310.):
  ref=iapws_liquid(t);raw=math.exp(q.log_sat(t,'liquid'));refs.append(dict(kind='liquid',T=t,referenceP=ref,modelP=raw,relative=(raw/ref-1)))
 result=dict(scope='finite ideal dry pseudo-component + pure water only, closed under pressure/volume mechanics, no kinetic boiling or real Mars prediction',archives={k:sha(D/k) for k in ('Q-218/results.json','Q-218/model.py','Q-219/results.json','Q-208/mineral.npz','Q-214/domain.json')},sourceInitial=dict(pore=yd.tolist(),T=Ts.tolist(),C=C.tolist(),E=E,S=s0),warmDirect=start,directEntropyGain=start['S']-s0,releases=release,transitions=transitions,serial=serial,serialWork=pvwork,serialWorkResidual=res,coldDirect=cold,coldReleases=cold_exp,chambers=chambers,windows=windows,overlaps=overlaps,referenceSaturation=refs)
 (P/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('warm',start['T'],start['P'],'serial work residual',res,'threshold',windows[-1]['threshold'])
 print('chambers',[(x['label'],x['controlHeatT'],x['result']['T'],x['result']['v'],x['result']['i'],x['result']['l'])for x in chambers]);print('saturation max relative',max(abs(x['relative'])for x in refs))
if __name__=='__main__':main()
