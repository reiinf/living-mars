"""Finite standalone release and the unmeasured geometry/resistance bracket."""
from run import *
def main():
 p=P/'results.json';data=json.loads(p.read_text());src=json.loads((D/'Q-249/results.json').read_text());rr={z['name']:z for z in src['runs']};rows=[];finite=[]
 z=rr['reopen-none'];a,b,e=get(z);s=f.ph(b);ice=b.frost
 for geo in ('nofilm','radial','axial'):
  for kn in (True,False):
   for binary in ('wallace','boynton'):
    ee=replace(e,geometry=geo,kn=kn,binary=binary);rate,paths0=series(ee,ice,s,s['xv'],False);rows.append(dict(case='warm actual finite counterfactual endpoint',policy=asdict(ee),frost=ice,B=s,rate=rate,paths=paths0,inventoryOverInitialRate=ice/rate if rate else None));print(geo,kn,binary,rate,ice/rate if rate else None)
  for dt in (.1,1.,10.,60.,600.,3600.):
   ee=replace(e,geometry=geo);b1,rec=release(b,ee,dt);finite.append(dict(geometry=geo,dt=dt,start=s,end=f.ph(b1),initialFrost=ice,finalFrost=b1.frost,record=rec,policy=asdict(ee)));print('finite',geo,dt,rec['released'])
 # Static geometry sweep at fixed vapor field only: not a constructed
 # time evolution or claim that this ice mass was created by the field.
 for fill in (.1,.5,.95,.99,1.):
  for geo in ('radial','axial'):
   ee=replace(e,geometry=geo);ff=ee.capacity*fill;rate,pp=series(ee,ff,s,s['xv'],False);rows.append(dict(case='static geometry sensitivity (not supported through-flow near plug)',policy=asdict(ee),frost=ff,B=s,rate=rate,paths=pp,inventoryOverInitialRate=ff/rate if rate else None))
 # Exact affinity zero and refusal from Q231 guards, not extrapolated by
 # the wall-series formula. The local film is not a new low-P flow solver.
 for geo in ('nofilm','radial','axial'):
  ee=replace(e,geometry=geo);xe=j.xe(s);rr0,pp=series(ee,ice,s,xe,False);assert rr0==0 and not pp
  rr1,pp=series(ee,ice,s,xe,True);assert rr1==0 and not pp
 guards=[];a0,b0,e0=get(rr['cold-lag']);ff=e0.capacity*.99;seed=replace(b0,w=b0.w-ff,frost=ff)
 try:f.coeff(m.phase(a0),f.ph(seed),e0.sleeve,ff)
 except ValueError as ex:guards.append(dict(case='Q214 existing ice relocated 99%',failure=str(ex)))
 else:raise AssertionError('99% must fail guard')
 q225=json.loads((D/'Q-225/results.json').read_text());lo=next(x['state']for x in q225['releases']if x['mode']=='reversible'and x['P']==636.);wide=replace(e0.sleeve,tube=replace(e0.sleeve.tube,wideProxy=True))
 try:f.coeff(lo,lo,wide,0.)
 except ValueError as ex:guards.append(dict(case='Q225 636Pa nondilute expanded counterfactual',failure=str(ex),pressure=lo['P'],xvap=lo['xv']))
 else:raise AssertionError('low P vapor must fail Q231 guard')
 # Zero-storage film is a quasi-steady conductance, not a resolved
 # transient. Record geometric relaxation/storage screening so no
 # sub-film-time result is mistaken for measured opening time.
 for z in rows:
  pp=[]
  for x in z['paths']:
   vol=x['Ag']*x['L'];De=x['D12']/(1+x['beta']);tau=x['L']**2/De if x['L'] else 0.;wv=vol*z['B']['P']*max(x['xbulk'],x['xeq'])/(RV*z['B']['T']);xs=x['xeq']-x['eta']*x['gap'];si=RV*x['rate']*math.log(x['xeq']/xs);sg=RV*x['rate']*math.log(xs/x['xeff']);pp.append(dict(filmVolume=vol,diluteEffectiveD=De,diffusiveRelaxationSeconds=tau,conditionalGasWaterCapacity=wv,interfaceChemicalEntropyRate=si,filmChemicalEntropyRate=sg))
  z['quasiSteadyScreen']=pp
 residence=[]
 for z in data['runs']:
  peak=z['f0'];integral=duration=0.;prev=z['f0'];npositive=0
  for ff in z['files']:
   ar=np.load(P/ff['name'])['flux']
   for kk,row in enumerate(ar):
    if (ff['start']+kk)%4!=3:continue
    dt,ice=row[0],row[8];peak=max(peak,ice);integral+=(prev+ice)*.5*dt;duration+=dt if ice>0 else 0.;npositive+=int(ice>0);prev=ice
  residence.append(dict(name=z['name'],peakAfterWall=peak,trapezoidIceTime=integral,secondsWithPositiveEndIce=duration,positiveEndSteps=npositive,inventoryTimeOverInput=integral/(z['f0']+z['capturedGross'])if z['f0']+z['capturedGross']else None,notMolecularLifetime=True))
 data.update(staticSeries=rows,finiteRelease=finite,guardControls=guards,residence=residence,sourceQ225SHA=sha(D/'Q-225/results.json'));p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
