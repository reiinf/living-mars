"""Recompute archived face ledgers independently of the Q202 update function."""
from model import *
from scipy.integrate import quad
from scipy.special import erfc
import argparse
checks=0
def check(ok,why):
 global checks;checks+=1
 if not ok:raise AssertionError(why)
def H(t,mode):
 if mode=='constant' or mode=='strict' or t<=310:return t
 return 310+quad(lambda u:float(cp(u)/cp(310)),310,t,epsabs=1.e-11)[0]
def hh(a,mode):return np.array([H(float(v),mode)for v in np.asarray(a).ravel()]).reshape(a.shape)
def audit(label):
 r=json.load(open(P/f'results-{label}.json'));a=np.load(P/f'{label}.npz');x,Q,S,TD,y,T,src,meta=opening(r['parent']);mode=r['mode'];base=[Q,S,TD,y,T]
 check(r['archiveSHA']==sha(P/f'{label}.npz'),('archive',label))
 for k,v in zip(('Q','S','TD','y','T'),base):check(np.array_equal(a[k],v),(label,k,'checkpoint'))
 check(np.array_equal(a['cap'],src['cap']),(label,'source cap'))
 E0=q.total(*[Q,S,y,T,src,x]);toa=np.longdouble(0.);Fsum=0.;peak=0.;rel=0.;fsource=0.
 for j,rec in enumerate(a['records']):
  Q1,S1,TD1,y1,T1,Fs,preS,preTD,preQ,sPre,phase,flux,ext=[a['steps_'+k][j]for k in ('Q','S','TD','y','T','F','preS','preTd','qPre','sPre','pore','flux','ext')]
  # Source change matches the one shared finite boundary, source cell capacity and receiver independent enthalpy quadrature.
  if len(Fs):
   dE=src['cap']*(T1-T);want=np.r_[Fs[1:]-Fs[:-1],-Fs[-1]]
   check(max(abs(dE-want))<3e-6,(label,j,'source cells'))
   dsoil=(hh(preTD,mode)-hh(TD,mode))@x['Cdeep']
   check(abs(dsoil[0]-Fs[0])<3e-6,(label,j,'source receiver'))
   Fsum+=Fs[0];fsource=max(fsource,abs(dE.sum()+Fs[0]))
  check(max(abs((hh(preTD,mode)@x['Cdeep'])-preS[:,2]))<2e-6,(label,j,'pre enthalpy'))
  check(max(abs((hh(TD1,mode)@x['Cdeep'])-S1[:,2]))<2e-6,(label,j,'post enthalpy'))
  d=(hh(TD1,mode)-hh(preTD,mode))*x['Cdeep'];f=flux-np.c_[flux[:,1:],np.zeros(1)]
  peak=max(peak,float(np.max(abs(d-f))))
  check(np.max(abs(d-f))<2e-5,(label,j,'dry faces',d-f))
  Ts,bulk,L=g.surface_decode(S1,p,q182.CS,q182.CD);geo=q182.atm.geometry(Q1,x['z'],p)[1]
  check(g.Tlo<=Ts[0]<=g.Thi and g.Tlo<=bulk[0]<=g.Thi,(label,j,'unchanged Q45 bounds'))
  check(np.min(TD1)>=g.Tlo and np.max(TD1)<=HI and np.max(preTD)<=HI,(label,j,'dry range'))
  check(np.all(np.isfinite(geo['T'])) and np.allclose(phase,q182.phase(y1,x['V']),rtol=0,atol=1e-10),(label,j,'pore and air'))
  toa+=np.longdouble(a['history'][j,2]);book=q.total(Q1,S1,y1,T1,src,x);dr=book-E0;dr[2]-=toa
  err=np.max(abs(dr)/np.maximum(1.,abs(E0)));rel=max(rel,float(err));check(err<2e-10,(label,j,'coupled cumulative'))
  Q,S,TD,y,T=Q1,S1,TD1,y1,T1
 check(abs(Fsum-r['sourceNetJm2'])<1e-6,(label,'finite total delivered'))
 check(abs((float((T-src['Tref'])@src['cap'])*float(x['m'].area[0]))-r['finalRemainingRelativeJ'])<.01,(label,'finite source remaining'))
 # Exact archived matched none overlap with old history at same absolute clock.
 matches=0
 if label=='none':
  old=np.load(D/'Q-194/none.npz');oldclock=old['records'][:,1]+old['records'][:,0]/2
  for j,rec in enumerate(a['records']):
   jj=np.where(oldclock==rec[1]+rec[0]/2)[0]
   if len(jj)!=1 or not np.array_equal(old['records'][jj[0]],rec):continue
   for k in ('Q','S','TD','y','T'):check(np.array_equal(a['steps_'+k][j],old['steps_'+k][jj[0]]),(label,j,k,'old overlap'))
   matches+=1
 # Strict stop must be native Q194. Extended rejection must replay atomically.
 if r['failure']:
  b=[v.copy()for v in (Q,S,TD,y,T)]
  try:
   if mode=='strict':q194.step(Q,S,TD,y,T,src,x,r['failure']['trialRecord'],r['micro'])
   else:step(Q,S,TD,y,T,src,x,r['failure']['trialRecord'],mode,r['micro'])
  except (ValueError,RuntimeError,ArithmeticError) as e:check(str(e)==r['failure']['error'],(label,'guard message'))
  else:raise AssertionError((label,'guard not reproduced'))
  check(all(np.array_equal(v,w)for v,w in zip(b,(Q,S,TD,y,T))),(label,'atomic rejection'))
 return dict(label=label,steps=r['nSteps'],maxDryFaceJm2=peak,maxSourceFaceJm2=fsource,maxRelativeBudget=rel,exactNoneOverlap=matches)
def controls():
 rows=[]
 # Slopes from independent quadrature, no artificial caloric jump.
 for mode in ('constant','mineral','rad'):
  for t in (155.,200.,309.9,310.,310.1,325.,349.9,350.):
   check(abs(h(t,mode)-H(t,mode))<1e-11,('enthalpy',mode,t))
 # Out-of-domain dry stock is rejected, not clamped, independent of surface.
 for t in (154.99,350.01):
  arr=np.array([t]);before=arr.copy()
  try:drycheck(arr)
  except ValueError:check(np.array_equal(before,arr),('dry guard immutable',t))
  else:raise AssertionError(('dry guard removed',t))
 # Preserve both original surface-temperature failure paths even though the dry stock is allowed hot.
 for t in (g.Tlo-1,g.Thi+1):
  old=np.full(5,320.);C=np.full(5,40000.);K=np.full(5,.76)
  Hbad=q164.CS*t+1e6*(-1 if t<g.Tlo else 1)
  try:diffuse(Hbad,0.,old,C,K,3600.,'rad')
  except ValueError as e:check('surface' in str(e),('surface guard',t))
  else:raise AssertionError('surface guard vanished')
 # Force many dry-only face temperatures below original limit; exact old path.
 rng=np.random.default_rng(202)
 for _ in range(100):
  td=rng.uniform(180,300,5);C=np.full(5,40000.);K=np.full(5,.76387482);surface=rng.uniform(185,265);W=.02
  Hg=q164.CS*surface+W*g.hs(surface,'ice',p)
  a=q164.diffuse(Hg,W,td,C,K,3600.)
  for mode in ('constant','mineral','rad'):
   b=diffuse(Hg,W,td,C,K,3600.,mode)
   check(all(np.array_equal(v,w)for v,w in zip(a,b)),('cold exact',mode))
 # Actual Q194 finite-source operation before old domain boundary: exact
 # overlap beyond a synthetic conduction solve and zero-source lineage.
 for label,jj in (('high',5),('high',26),('small',5)):
  rr=RESULTS[label];old=np.load(D/'Q-194'/f'{label}.npz');x,*_,src,meta=q194.opening(rr['parent'],False)
  Q,S,TD,y,T=[old['steps_'+k][jj].copy()for k in ('Q','S','TD','y','T')];rec=old['records'][jj+1]
  n=q194.step(Q,S,TD,y,T,src,x,rec,60.)
  for mode in ('constant','mineral','rad'):
   e=step(Q,S,TD,y,T,src,x,rec,mode,60.)
   check(all(np.array_equal(val,b)for val,b in zip(n[:5],e[:5])),(label,jj,mode,'finite source cold overlap'))
 return rows
if __name__=='__main__':
 controls();rows=[audit(l)for l in ('strict','none','constant','mineral','rad','refined')if (P/f'results-{l}.json').exists()]
 result=dict(modelSHA=sha(P/'model.py'),experimentSHA=sha(P/'experiment.py'),verifySHA=sha(P/'verify.py'),checks=checks,cases=rows,cp310=float(cp(310)),cp350=float(cp(350)),enthalpy350=float(h(350,'mineral')),radFactor350=float(factor(np.array([350.]),'rad')[0]))
 (P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
