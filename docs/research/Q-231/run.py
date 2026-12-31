"""One actual source time per experiment; finite near-base gas escrow.
Conditional straight tubes, no regional aperture/vent forecast.
"""
from model import *
import json,hashlib,time
from dataclasses import asdict
SKEY=('T','d','w','U','V','C','Vg','pd','pv','P','v','i','l','H','S','xv')
FKEY=('dt','heat','heatDS','adv_dn','adv_dd','adv_dw','adv_H','adv_DS','adv_mu','adv_Kn','adv_Re','adv_Ma','adv_wall','diff_dn','diff_dd','diff_dw','diff_H','diff_DS','diff_mu','diff_Kn','diff_Re','diff_Ma','diff_wall','diff_D')

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def sx(x):return np.array([x[k]for k in SKEY],float)
def escrow(label):
 x,Q,S,TD,y=old.opening('fast_day',0);src=[];archive='Q-188/large_hot.npz'
 if label=='q214-opening':
  f=np.load(D/archive);assert np.array_equal(f['Q'],Q) and np.array_equal(f['S'],S) and np.array_equal(f['y'],y)
 elif label in ('q208-mineral','q208-none'):
  archive='Q-208/'+label.split('-')[-1]+'.npz';f=np.load(D/archive);Q,S,TD,y=[f['steps_'+k][-1].copy()for k in ('Q','S','TD','y')]
  if label=='q208-mineral':src=[f['cap'].tolist(),f['steps_T'][-1].tolist()]
 else:raise ValueError(label)
 Q,T,Pr,pv=old.air(Q,x);row=Q[0,0].copy();Va=.1;d=(Pr-pv)*Va/(R*T);v=pv*Va/(RV*T)
 if d>=row[0]-row[5] or v>=row[6]:raise ValueError('finite column donor')
 F=float(S[0,0]);Ts,_,L=old.ground.surface_decode(S,old.p,CS,old.CD);Ts=float(Ts[0]);L=float(L[0]);I=F-L
 ug=d*(CP-R)*T+v*(old.hv(T)-RV*T);us=float(S[0,1])-PR*(I*q.VI+L*q.VL)
 # Only a 0.1m^3/m^2 near-base gas sub-bank; its gas enthalpy and co-moving
 # momentum are debited exactly once from the archived local lower row.
 # U conversion, KE and pressure reference shift are fixed outside offsets.
 u=row[1:4]/row[0];ke=.5*float(u@u);H=d*(CP*T+ke)+v*(old.hv(T)+ke);mom=(d+v)*u
 rem=row.copy();rem[0]-=d+v;rem[1:4]-=mom;rem[4]-=H;rem[5]-=v;rem[6]-=v
 a=Bank(float(y[0]),float(y[1]),float(y[2]),x['V'],0.);b=Bank(d,F+v,ug+us,Va+I*q.VI+L*q.VL,CS)
 initialSg=d*q.s_d(T,Pr-pv)+(v*q.s_v(T,pv)if v else 0.);initialSs=CS*math.log(Ts/TM)+(I*q.s_c(Ts,'ice')if I else 0.)+(L*q.s_c(Ts,'liquid')if L else 0.)
 sb=phase(b);assert sb['S']+1e-8>=initialSg+initialSs
 fixed=float(H+S[0,1]-b.U);delta=H-ug
 meta=dict(label=label,archive=archive,archiveSHA=sha(D/archive),x=dict(V=x['V'],path=x['path'],K=x['poreK']),a=asdict(a),b=asdict(b),archivedAir=dict(T=T,P=Pr,pv=float(pv),row=row.tolist(),remainingRow=rem.tolist(),gasDebit=[d,v,H],gasMomentum=mom.tolist(),kinetic=float((d+v)*ke),gasU=ug,Vgas=Va,gasHminusU=delta),surface=dict(T=Ts,I=I,L=L,F=F,storedE=float(S[0,1]),U=us,C=CS),fixedOutsideOffset=fixed,receiverEntropyGain=sb['S']-initialSg-initialSs,sourceNodes=src,openingA=phase(a),openingB=sb)
 return a,b,meta

def compact(st,dt):
 av,df=st['trans'];ka,kd=av['coeff'],df['coeff'];return [dt,st['heat'],st['heatDS'],av['dn'],av['dd'],av['dw'],av['H'],av['dS'],ka['mu'],ka['kn'],ka['Re'],ka['Mach'],ka['wall']['maxRatio'],df['dn'],df['dd'],df['dw'],df['H'],df['dS'],kd['mu'],kd['kn'],kd['Re'],kd['Mach'],kd['wall']['maxRatio'],kd['D']]

def run(case,a,b,e,K,duration,maxdt,strict=False):
 A0,B0=phase(a),phase(b);t=0.;rows=[];rA=[];rB=[];midA=[];midB=[];postA=[];postB=[];alltags=[];gross=np.zeros((2,2,2));rejects=0;failure=None
 tags=([0.,0.,0.,a.w],[0.,0.,0.,a.d]);tag0=np.array(tags);initA,initB=a,b
 first=None
 while t<duration-1e-10:
  sa,sb=phase(a),phase(b)
  try:c=coefficients(sa,sb,e)
  except ValueError as ex:failure=str(ex);break
  if first is None:first=c
  h=min(duration-t,suggested_dt(sa,sb,c,maxdt,K));before=(a,b,tags)
  for n in range(35):
   try:a1,b1,t1,st=step(a,b,e,h,K,tags);break
   except ValueError as ex:
    rejects+=1;h*=.5
    assert before==(a,b,tags)
    if n==34 or h<1e-9:failure=str(ex);break
  if failure:break
  a,b,tags=a1,b1,t1;t+=h
  av,df=st['trans'];rows.append(compact(st,h));rA.append(sx(st['endingA']));rB.append(sx(st['endingB']));midA.append(sx(av['afterA']));midB.append(sx(av['afterB']));postA.append(sx(df['afterA']));postB.append(sx(df['afterB']));alltags.append([av['tags'],df['tags']]);
  for k,tr in enumerate((av,df)):
   for j,f in enumerate((tr['dd'],tr['dw'])):gross[k,j,0 if f>=0 else 1]+=abs(f)
  # Measure finite thermal/flow budget after actual accepted transaction.
  assert abs(a.d+b.d-initA.d-initB.d)<1e-13 and abs(a.w+b.w-initA.w-initB.w)<1e-11 and abs(a.U+b.U-initA.U-initB.U)<1e-5
 f=P/f'{case}.npz';n=len(rows)
 np.savez_compressed(f,A0=sx(A0),B0=sx(B0),tags0=tag0,A=np.asarray(rA).reshape(n,len(SKEY)),B=np.asarray(rB).reshape(n,len(SKEY)),advA=np.asarray(midA).reshape(n,len(SKEY)),advB=np.asarray(midB).reshape(n,len(SKEY)),diffA=np.asarray(postA).reshape(n,len(SKEY)),diffB=np.asarray(postB).reshape(n,len(SKEY)),flux=np.asarray(rows).reshape(n,len(FKEY)),tags=np.asarray(alltags).reshape(n,2,2,4))
 endA,endB=phase(a),phase(b);result=dict(case=case,tube=asdict(e),K=K,duration=duration,maxdt=maxdt,acceptedSeconds=t,steps=n,reductions=rejects,failure=failure,initialA=A0,initialB=B0,finalA=endA,finalB=endB,tagFinal=tags,gross=gross.tolist(),netWaterToB=b.w-initB.w,netDryToB=b.d-initB.d,entropyGain=endA['S']+endB['S']-A0['S']-B0['S'],initialCoeff=first,maxWallRatio=max([r[12] for r in rows]+[r[22]for r in rows]+[0.]),archive=f.name,archiveSHA=sha(f))
 print(case,'n',n,'sec',t,'water',result['netWaterToB'],'dry',result['netDryToB'],'dP',endA['P']-endB['P'],'failure',failure,flush=True)
 return result

def thermal_only(a,b,K,tube,dt=600.,name="warm-thermal-only"):
 # A hot source directly coupled to pore persists only in a counterfactual
 # Q218 geometry. Heat crosses the inherited finite surface contact; tube
 # stays closed. Observe first times liquid vanishes / kinetics would be
 # supported; no artificial opening trigger asserted for physical Mars.
 start=(phase(a),phase(b));rows=[];freeze=None;eligible=None;wideEligible=None;t=0.;lastL=start[0]['l'];maxsec=6*88775.;
 for _ in range(math.ceil(maxsec/dt)):
  sa,sb=phase(a),phase(b);h=min(dt,maxsec-t);heat=K*h*(sa['T']-sb['T']);a1=replace(a,U=a.U-heat);b1=replace(b,U=b.U+heat);aa,bb=phase(a1),phase(b1)
  ds=aa['S']+bb['S']-sa['S']-sb['S'];assert ds>=-1e-8 and (sa['T']-sb['T'])*(aa['T']-bb['T'])>=-1e-8
  t+=h;a,b=a1,b1;why=None
  try:coefficients(aa,bb,tube)
  except ValueError as ex:why=str(ex)
  if aa['l']==0 and lastL>0 and freeze is None:freeze=dict(t=t,previous=t-h,A=aa,B=bb)
  if why is None and eligible is None:eligible=dict(t=t,previous=t-h,A=aa,B=bb)
  if wideEligible is None:
   try:coefficients(aa,bb,replace(tube,wideProxy=True))
   except ValueError:pass
   else:wideEligible=dict(t=t,previous=t-h,A=aa,B=bb)
  rows.append(dict(t=t,heat=heat,dS=ds,A=aa,B=bb,kineticGuard=why));lastL=aa['l']
  if t>=maxsec:break
 f=P/(name+'.json');f.write_text(json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n')
 # Split if files exceed requested limit; use compressed arrays for main
 # physical values and store only guard codes, actual history kept jointly.
 f.unlink();f=P/(name+'.npz');np.savez_compressed(f,A0=sx(start[0]),B0=sx(start[1]),A=np.array([sx(r['A'])for r in rows]),B=np.array([sx(r['B'])for r in rows]),flux=np.array([[r['t'],r['heat'],r['dS']]for r in rows]),guard=np.array([r['kineticGuard'] or ''for r in rows]))
 return dict(initialA=start[0],initialB=start[1],finalA=phase(a),finalB=phase(b),K=K,dt=dt,maxsec=maxsec,archive=f.name,sha=sha(f),n=len(rows),firstAllFrozen=freeze,firstKineticallyEligible=eligible,firstWideProxyEligible=wideEligible),a,b

def main():
 banks={label:escrow(label)for label in ('q214-opening','q208-mineral','q208-none')};L=banks['q214-opening'][2]['x']['path'];K=banks['q214-opening'][2]['x']['K'];runs=[]
 cfg=[('opening-sealed','q214-opening',0,.00025,True,True,K,600.,10.,'conditional-open',False,1.),('opening-conditional','q214-opening',1,.00025,True,True,K,600.,10.,'conditional-open',False,1.),('opening-refined','q214-opening',1,.00025,True,True,K,600.,1.,'conditional-open',False,1.),('opening-small-radius','q214-opening',1,.00010,True,True,K,600.,10.,'conditional-open',False,1.),('opening-adv-only','q214-opening',1,.00025,True,False,K,600.,10.,'conditional-open',False,1.),('opening-diff-only','q214-opening',1,.00025,False,True,K,600.,10.,'conditional-open',False,1.),('opening-wall-strict','q214-opening',1,.00025,True,True,K,600.,10.,'strict-linear-wall',False,1.),('opening-measured','q214-opening',1,.00025,True,True,K,600.,10.,'conditional-open',True,1.),('mineral-conditional','q208-mineral',1,.00025,True,True,K,600.,10.,'conditional-open',False,1.),('none-conditional','q208-none',1,.00025,True,True,K,600.,10.,'conditional-open',False,1.),('none-small-radius','q208-none',1,.00010,True,True,K,600.,10.,'conditional-open',False,1.),('mineral-wall-strict','q208-mineral',1,.00025,True,True,K,600.,10.,'strict-linear-wall',False,1.),('mineral-viscosity-proxy','q208-mineral',1,.00025,True,True,K,600.,10.,'conditional-open',False,1.3)]
 for name,label,N,r,adv,diff,k,s,dt,wall,strict,mu in cfg:
  a,b,meta=banks[label];e=Tube(r,L,N,mu,adv,diff,wall,strict);runs.append(dict(label=label,**run(name,a,b,e,k,s,dt)))
 # Warm source exact prior counterfactual, real finite Q208 source nodes.
 a,b,meta=banks['q208-mineral'];caps,temps=map(np.array,meta['sourceNodes']);aw=replace(a,C=float(caps.sum()),U=float(a.U+caps@temps));sw=phase(aw)
 q218=json.loads((D/'Q-218/results.json').read_text())['isolatedDirectContact'];assert abs(sw['T']-q218['sourceClosingT'])<1e-8
 ew=Tube(.00025,L);warm_guard=None
 try:coefficients(sw,phase(b),ew)
 except ValueError as ex:warm_guard=str(ex)
 assert warm_guard
 # Alternative full equilibrium of only the finite pore/receiver, not
 # entire atmosphere. Exclude thermal ground C in separate control, while
 # retaining exactly same extracted gas, the old F=0 surface inactive.
 whole=q225.rigid(aw.d+b.d,aw.w+b.w,aw.C+b.C,aw.V+b.V,aw.U+b.U)
 bb=replace(b,U=meta['archivedAir']['gasU'],C=0.) # mineral F=0, b.V=0.1 exact
 assert meta['surface']['F']==0 and b.V==.1
 gas_only=q225.rigid(aw.d+bb.d,aw.w+bb.w,aw.C,aw.V+bb.V,aw.U+bb.U)
 thermal,_,_=thermal_only(aw,b,K,ew)
 thermalRefined,_,_=thermal_only(aw,b,K,ew,300.,'warm-thermal-refined')
 eligible=thermal['firstKineticallyEligible'];wide=thermal['firstWideProxyEligible']
 if eligible is not None:
  # Begin a SEPARATE conditional test at that exact saved state; no claim
  # pore actually opens in response to guard. Provenance starts correctly
  # because no gas-mass exchange took place during thermal-only interval.
  def bank(s):return Bank(*(s[k]for k in ('d','w','U','V','C')))
  runs.append(dict(label='warm-thermal-only eligible checkpoint',**run('warm-eligible',bank(eligible['A']),bank(eligible['B']),ew,K,600.,10.)))
 if wide is not None:
  def bank(s):return Bank(*(s[k]for k in ('d','w','U','V','C')))
  for name,wall,mu in [('warm-wide-proxy','conditional-open',1.),('warm-wide-viscosity-proxy','conditional-open',1.3),('warm-wide-wall-strict','strict-linear-wall',1.)]:
   ee=replace(ew,wideProxy=True,wall=wall,muScale=mu);runs.append(dict(label='warm-thermal-only wide proxy checkpoint',**run(name,bank(wide['A']),bank(wide['B']),ee,K,600.,10.)))
 q225res=json.loads((D/'Q-225/results.json').read_text());lowP=[]
 for rr in q225res['releases']:
  if rr['mode']=='reversible' and rr['P'] in (636.,611.657,600.):
   z=rr['state'];kn=9e-6*(z['T']/200)*(600/z['P'])/ew.r;lowP.append(dict(P=z['P'],T=z['T'],xvap=z['xv'],KnRadiusProxy=kn,strictFlowSupported=False,reasons=['Kn>.01','xvap>.25'],scope='Q225 expanded counterfactual gas, only applicability screen for Q57 tube; not same geometric state'))
 result=dict(lowPApplicability=lowP,scope='conditional finite gas-only geometric controls, no field aperture, active IX unchanged',stateKeys=SKEY,fluxKeys=FKEY,banks={k:v[2]for k,v in banks.items()},runs=runs,warm=dict(initialA=sw,initialB=phase(b),guard=warm_guard,wholeFiniteEquilibrium=whole,gasOnlyFiniteEquilibrium=gas_only,gasOnlyInitialB=phase(bb),thermal=thermal,thermalRefined=thermalRefined),sourceSHAs={f:sha(D/f)for f in ('Q-182/model.py','Q-218/model.py','Q-225/model.py','Q-225/results.json','Q-188/large_hot.npz','Q-208/mineral.npz','Q-208/none.npz','Q-218/results.json')})
 (P/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('warm',warm_guard,'finite equilibrium',whole['T'],whole['l'],'without surface',gas_only['T'],gas_only['l'],'freeze',None if not thermal['firstAllFrozen']else thermal['firstAllFrozen']['t'],'eligible',None if not eligible else eligible['t'],flush=True)
if __name__=='__main__':main()
