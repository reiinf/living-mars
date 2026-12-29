"""Independent 80-digit solution of signed constant-coeff moving fronts, static
sealed compression, donor solutes and mass. No import of solver internals.
Usage python oracle.py /tmp/q26-probes.ndjson
"""
from decimal import Decimal as D,getcontext
import json,sys,math
getcontext().prec=85
Z=D(0); O=D(1)
def d(x):return D.from_float(x) if isinstance(x,float) else D(x)
def close(a,b,abs_tol=1e-10,rel_tol=2e-10):
 return abs(float(a)-float(b))<=abs_tol+rel_tol*max(abs(float(a)),abs(float(b)))
# Direct (unshifted) primitive intentionally differs from the solver's stable log1p expansion.
def time(z0,z1,a,b,m):
 if z0==z1:return Z
 if m<=0:return D('Infinity')
 if a==0 and b>0:return (z1-z0)/(b*m)
 if a+b*z0<=0 or a+b*z1<=0:return D('Infinity')
 if b==0:return (z1*z1-z0*z0)/(2*a*m)
 return ((z1-z0)/b-a*((a+b*z1)/(a+b*z0)).ln()/(b*b))/m

def situation(p,s):
 q=d(p['areaM2'])*d(p['deltaTheta']);rho=d(p['densityKgM3']);z=d(s['frontM']);V=(d(s['donorWaterKg'])+d(s['donorSaltKg']))/rho;cap=min(d(p['depthM']),z+V/q);rg=rho*d(p['gravityMS2']); B=q/d(p['pondAreaM2']) if p['headMode']=='falling' else Z;H=V/d(p['pondAreaM2']) if p['headMode']=='falling' else d(p['imposedHeadM']);a=d(p['capillaryPa'])+d(p['externalDiffPa'])+rg*(H+B*z);b=rg*(d(p['directionDownCos'])-B);mob=d(p['permeabilityM2'])/(d(p['viscosityPaS'])*d(p['deltaTheta']));
 tension=d(p['ambientPa'])-d(p['capillaryPa'])<d(p['vaporPa']);bulk=d(p['ambientPa'])+d(p['externalDiffPa'])>=d(p['vaporPa']);supported=bulk and (not tension or p['allowUnsupportedTension']);return q,V,z,cap,a,b,mob,supported,tension,bulk

def expected(p,s,t):
 q,V,z,cap,a,b,mob,ok,tension,bulk=situation(p,s);limit=cap;orig=z
 if b<0:limit=min(limit,-a/b)
 if not ok or not p['connected'] or cap<=z or mob==0 or (a+b*z<=0 and not(z==0 and a==0 and b>0)) or t==0:znew=z
 elif time(z,limit,a,b,mob)<=t:znew=limit
 else:
  low=z;high=limit
  for _ in range(220):
   x=(low+high)/2
   if time(orig,x,a,b,mob)>t:high=x
   else:low=x
  znew=(low+high)/2
 frac=min(O,(znew-z)*q/V) if V>0 else Z
 flux=[d(s['donorWaterKg'])*frac,d(s['donorSaltKg'])*frac,d(s['donorTracerMol'])*frac]
 return znew,flux,ok,tension,q,orig,cap

def sealed(p,s,G):
 q,V,z,cap,a,b,mob,ok,tension,bulk=situation(p,s);P=d(p['ambientPa']);G=d(G);F0=a+b*z;B=b*G/q
 if not ok or not p['connected'] or cap<=z or mob==0 or F0<0 or (F0==0 and (z!=0 or B<=P)):return z,Z,P
 xcap=min(O,(cap-z)*q/G)
 def f(x):return F0+B*x-P*x/(1-x) if x<1 else -D('Infinity')
 if f(xcap)>0:x=xcap
 else:
  # Solve F0 + (B-F0-P)x − B*x² = 0 rather than iterate pressure function.
  if B==0:x=F0/(F0+P)
  elif F0==0:x=(B-P)/B
  else:
   # Use high precision stable positive admissible root of concave pressure condition.
   C=B-F0-P;disc=(C*C+4*B*F0).sqrt();roots=[(C+disc)/(2*B),(C-disc)/(2*B)];good=[y for y in roots if 0<y<1];assert len(good)==1,(p,s,G,roots);x=good[0]
  x=min(xcap,x)
 return z+x*G/q,x*G,P/(1-x)

def check(c):
 p,s,t,a,split=c['p'],c['s'],d(c['t']),c['a'],c['split'];z,flux,ok,tension,q,z0,cap=expected(p,s,t)
 zz=d(a['frontM']);maxerr=abs(float(zz-z));assert close(zz,z,5e-13,1e-10),(c['id'],'front',zz,z)
 assert zz>=z0 and zz<=cap+D('1e-12');assert a['gate']['supported']==ok and a['gate']['tension']==tension
 m=[('WaterKg','WaterKg'),('SaltKg','SaltKg'),('TracerMol','TracerMol')];err=[0.,0.,0.];bal=[0.,0.,0.];sem=abs(a['frontM']-split['frontM']);assert close(a['frontM'],split['frontM'],5e-13,1e-10),(c['id'],'semigroup')
 for i,(tag,_) in enumerate(m):
  want=flux[i];got=d(a['transferred'+tag]);err[i]=abs(float(want-got));assert close(want,got,2e-10,1e-9),(c['id'],tag,want,got)
  before=d(s['donor'+tag])+d(s['receiver'+tag]);after=d(a['donor'+tag])+d(a['receiver'+tag]);bal[i]=abs(float(before-after));assert close(before,after,1e-13,2e-12)
  assert all(d(a[k+tag])>=0 for k in ['donor','receiver','transferred']);assert close(a['donor'+tag],d(s['donor'+tag])-want,1e-10,2e-10)
  assert close(a['receiver'+tag],d(s['receiver'+tag])+want,1e-10,2e-10)
 if c['gas'] is not None:
  v=c['sealed'];z1,vol,P=sealed(p,s,c['gas']);dzs=abs(float(z1-d(v['maxFrontM'])));dvs=abs(float(vol-d(v['maxSolutionM3'])));dps=abs(float(P-d(v['gasPressureAtLimitPa'])));assert close(z1,v['maxFrontM'],1e-12,1e-10) and close(vol,v['maxSolutionM3'],1e-12,1e-10) and close(P,v['gasPressureAtLimitPa'],2e-6,1e-9),(c['id'],'sealed',z1,v,P)
 else:dzs=dvs=dps=0
 return [maxerr,*err,*bal,sem,dzs,dvs,dps],bool(not flux[0])

if __name__=='__main__':
 keys=['frontM','waterKg','saltKg','tracerMol','waterClosureKg','saltClosureKg','tracerClosureMol','semigroupM','sealedFrontM','sealedVolumeM3','sealedGasPressurePa'];mx=dict.fromkeys(keys,0.);N=E=B=0;worst_rel_time=0.;noMoveIDs=[]
 for line in open(sys.argv[1]):
  c=json.loads(line)
  if c.get('call')=='elapsed':
   v=time(*[d(c[k]) for k in ['z0','z1','alpha','beta','M']]);assert math.isfinite(float(v)) and c['v'] is not None and close(v,c['v'],1e-11,1e-9),(c['id'],v,c['v']);worst_rel_time=max(worst_rel_time,abs(float(v)-c['v'])/max(1e-30,abs(float(v))));E+=1;continue
  e,blocked=check(c);B+=int(blocked);N+=1
  if blocked and not c['id'].startswith('random-'):noMoveIDs.append(c['id'])
  for k,x in zip(keys,e):mx[k]=max(mx[k],x)
 print(json.dumps({'trajectories':N,'sealedStaticControls':N-24,'elapsedControls':E,'noMovementControls':B,'noMovementNamedControls':noMoveIDs,'maxAbsoluteError':mx,'worstElapsedRelativeError':worst_rel_time,'scope':'Independent direct Decimal integral plus sealed quadratic root; finite carrier mass and solute ledger; no claim of controlled phase physics or site calibration.'},indent=2))
