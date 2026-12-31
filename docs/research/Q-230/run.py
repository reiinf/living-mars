"""Actual Q218 pore, Q224 archived alternatives, Q219 finite contacts."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import brentq
import model as m
P=m.P;D=m.D;c=m.c;q=m.q
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def main():
 j=json.load(open(D/'Q-224/results.json'));d,w,V,U=[j['stock'][k] for k in ('dry','water','V','U')]
 groups=[];records=[];diagnostics=[];rejects=[];pure=[]
 def guarded(y,tag,law='HD'):
  old=np.array(y);xx=old.copy()
  try:z=m.decode(xx,V,tag,law);reason=None
  except ValueError as ex:z=None;reason=str(ex)
  assert np.array_equal(old,xx)
  return z,reason
 # Exact source-supported threshold in α at both ends (other stock differs).
 thresholds={}
 for F in (0.,1.):
  a=brentq(lambda a:m.at(m.TMIN,d,w,V,a,F)['iceToLiquidChemicalDifference'],.01,.95,xtol=1e-12)
  thresholds['alpha_at_fraction_'+str(F)]=a
 coldT=brentq(lambda T:q.phase_delta(T,q.at(T,d,w,V,0.)['P'])-m.RU*T*m.TRACE,273.,m.TMIN,xtol=1e-12)
 coldU=q.at(coldT,d,w,V,0.)['U']
 for tag in (.05,.1,.2,.3,.5,.89):
  dom=m.fraction_domain(d,w,V,tag)
  group=dict(tag=tag,strictFractionDomain=list(dom)if dom else None,coldTraceProofUpperT=coldT,coldTraceProofUpperU=coldU)
  if dom:
   fs=sorted(set([dom[0],(dom[0]+1)/2,1.]+[f for f in (0.01,.1,.25,.5,.75,.9,.99)if f>=dom[0]]))
   for F in fs:
    state=m.coexist(d,w,V,tag,F);z,why=guarded([d,w,state['U']],tag)
    assert z is not None,why
    records.append(dict(kind='supported mixed boundary',tag=tag,requestedFraction=F,openingU=state['U'],state=state,inverse=z))
   a=m.coexist(d,w,V,tag,dom[0]);b=m.coexist(d,w,V,tag,1.)
   group.update(mixedT=[a['T'],b['T']],mixedU=[a['U'],b['U']],energyDistanceFromColdProofToMixed=a['U']-coldU,liquidAtLowerSupport=a['l'],unsupportedEnergyInterval=[coldU,q.at(m.TMIN,d,w,V,0.)['U'] if dom[0]==0. else a['U']])
  else:group['unsupportedEnergyInterval']=[coldU,m.at(m.TMIN,d,w,V,tag,1.)['U']]
  # Diagnostic only: extrapolate HD a few hundredths K separately, and
  # prove the strict state is not returned for unsupported energy.
  dd=[]
  for F in (0.,.1,.25,.5,.75,.9,1.):
   state=m.coexist(d,w,V,tag,F,diagnostic=True)
   if state['T']<m.TMIN:
    z,why=guarded([d,w,state['U']],tag)
    # Strict cold stability may be provable in a different state, but
    # never return an extrapolated liquid/mixed equilibrium.
    assert z is None or z['l']==0
    diagnostics.append(dict(tag=tag,F=F,conditional=state,strictReason=why,strictAccepted=z is not None))
   dd.append(state)
  group['unvalidatedAnalyticIncipientT']=dd[0]['T'];group['unvalidatedAnalyticEndMeltT']=dd[-1]['T']
  group['unvalidatedAnalyticIncipientU']=dd[0]['U'];group['unvalidatedAnalyticEndMeltU']=dd[-1]['U']
  group['fractionAtSourceMinimum']=dom[0]if dom else None
  # Strict all-liquid gap after unsupported melt can resume if stable.
  for T in (m.TMIN,273.155,TM:=m.TM):
   a=m.at(T,d,w,V,tag,1.)
   z,why=guarded([d,w,a['U']],tag)
   if a['iceToLiquidChemicalDifference']<=0 and z is not None and z['l']>0 and z['i']==0:
    records.append(dict(kind='supported liquid',tag=tag,requestedTemperature=T,openingU=a['U'],state=a,inverse=z))
  groups.append(group)
 # Pure ice proof, gap and old warm/zero tag exact parity.
 for tag in (.1,.5,.89):
  for T in (273.0,273.1,273.120,273.125,273.14,273.15,273.151,273.155):
   a=q.at(T,d,w,V,0.);z,why=guarded([d,w,a['U']],tag)
   pure.append(dict(tag=tag,T=T,openingU=a['U'],accepted=z is not None,state=z,reason=why))
 cold=[]
 for a in j['cold']:
  ar=np.load(D/a['file']);nn=0
  for y in ar['steps_y']:
   for law in ('HD','Zheng'):
    old=c.decode(y,V,.89,law);new=m.decode(y,V,.89,law);assert old==new;nn+=1
  cold.append(dict(file=a['file'],SHA=sha(D/a['file']),exact=nn))
 warm=[]
 for x in j['controls']+j['volumeAndReferenceSensitivity']:
  tag=x['tag'];law=x['law'];va=x.get('Va',m.VA);ph=x.get('PH',m.PH);y=[d,w,x['E']]
  old=c.decode(y,V,tag,law,va,ph);new=m.decode(y,V,tag,law,va,ph);assert old==new
  warm.append(dict(tag=tag,law=law,U=x['E'],Va=va,PH=ph,exact=True))
 # Q224 zero-tag exact all mixed/warm Q218 control roots, including the
 # previous pure ice-liquid plateau and 310K outside Zheng wet domain.
 z0=json.load(open(D/'Q-218/results.json'));zero=0
 for x in z0['calorimetryControls']:
  y=[d,w,x['state']['U']];assert m.decode(y,V,0.,'Zheng')==c.decode(y,V,0.,'Zheng');zero+=1
 # Strict unsupported branch: α=.89 all F below source, Zheng mixed rejected,
 # pressure/reference guards inherited. Diagnostic only no fallback.
 for tag,F,law in [(.89,.5,'HD'),(.5,.2,'HD'),(.1,.5,'Zheng')]:
  a=m.coexist(d,w,V,tag,F,diagnostic=True);z,why=guarded([d,w,a['U']],tag,law)
  assert z is None
  rejects.append(dict(tag=tag,F=F,law=law,U=a['U'],reason=why))
 # Q219 finite contact numerical straddling tests: exact archived surface
 # F, E, pressure, K; deliberately chosen energy +/-0.01 J near accepted
 # phase boundary is only a local event test, not a world scenario.
 q219=m.load('q230_q219','Q-219/model.py');contacts=[]
 hfile=D/'Q-219/seal-q214-opening-both_warm.json';coldfile=D/'Q-219/seal-q214-opening-cold_opening_overlap.json'
 for tag in (.1,.2):
  a=m.coexist(d,w,V,tag,0.);b=m.coexist(d,w,V,tag,1.)
  for name,yU,file,seconds,micro in [
   ('ice-to-mixed',a['U']-.01,hfile,.04,.01),('mixed-to-ice',a['U']+.01,coldfile,.04,.01),
   ('mixed-to-liquid',b['U']-.01,hfile,2.,1.),('liquid-to-mixed',b['U']+.01,coldfile,2.,1.)]:
   src=json.load(open(file));y=np.array([d,w,yU]);before=m.decode(y,V,tag)
   en,yn,meta=q219.sealed_micro(src['F'],src['openingE'],y,V,src['pressure'],src['K'],seconds,micro,
    pore_phase=lambda y,V:m.phase(y,V,tag)[:7],pore_entropy=lambda y,V:m.decode(y,V,tag)['S'])
   end=m.decode(yn,V,tag)
   phases=lambda x:'mixed'if x['i']>0 and x['l']>0 else 'ice'if x['i']>0 else 'liquid'
   assert name==phases(before)+'-to-'+phases(end),(name,phases(before),phases(end))
   contacts.append(dict(name=name,tag=tag,source=str(file.relative_to(D)),SHA=sha(file),openingY=y.tolist(),openingPore=before,
    openingSurfaceE=src['openingE'],closingY=yn.tolist(),closingPore=end,closingSurfaceE=en,F=src['F'],V=V,K=src['K'],pressure=src['pressure'],seconds=seconds,micro=micro,meta=meta))
 # Unsupported positive-tag .89 cooling from TMIN liquid, crossing the
 # near-triple gap; sealed_micro must reject before any external mutation.
 tag=.89;a=m.at(m.TMIN,d,w,V,tag,1.);y=np.array([d,w,a['U']+.001]);before=y.copy();src=json.load(open(coldfile))
 try:q219.sealed_micro(src['F'],src['openingE'],y,V,src['pressure'],src['K'],1.,1.,
     pore_phase=lambda y,V:m.phase(y,V,tag)[:7],pore_entropy=lambda y,V:m.decode(y,V,tag)['S'])
 except ValueError as ex:rejects.append(dict(tag=tag,law='HD',case='cooling finite contact blocked before unsupported gap',reason=str(ex),unchanged=np.array_equal(before,y)))
 else:raise AssertionError('gap skipped')
 sources={x:sha(D/x)for x in ('Q-224/model.py','Q-224/results.json','Q-218/model.py','Q-218/results.json','Q-219/model.py','Q-32/dissolution/model.py')}
 ans=dict(scope='Strict conditional HD mixed phase only, analytic diagnostics separated; no live change',sources=sources,stock=j['stock'],
  thresholds=thresholds,groups=groups,accepted=records,unsupportedAnalyticDiagnostics=diagnostics,pureIce=pure,coldParity=cold,warmParity=warm,zeroParity=zero,rejects=rejects,contacts=contacts)
 (P/'results.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')
 print('thresholds',thresholds,'groups',groups,'records',len(records),'diagnostics',len(diagnostics),'contacts',len(contacts),'parity',sum(x['exact']for x in cold),len(warm),zero)
if __name__=='__main__':main()
