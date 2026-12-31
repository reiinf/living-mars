"""One actual Q182 full local operator cold replay; one controlled warm trial.
No global engine, no alteration of original modules, no live publication.
"""
from model import *
import json,hashlib,time

def main():
 x,Q,S,TD,y=q.opening('fast_day',0);a=np.load(D/'Q-182/sealed.npz');assert all(np.array_equal(a[k],v) for k,v in zip(('q','s','td','y'),(Q,S,TD,y)))
 rec=a['records'][0];f=patched_step();start=time.process_time();qn,sn,td,yn,st=f(Q,S,TD,y,x,rec,'sealed',10.)
 check={k:bool(np.array_equal(v,a['steps_'+k][0])) for k,v in zip(('q','s','td','y'),(qn,sn,td,yn))};assert all(check.values()),check
 # Warm Q214 plateau/air interface control with exact initial stocks and
 # explicit finite opening enthalpy delta. Only 10 actual forcing seconds.
 # Q218 pressure-corrected ideal pore is a separate branch, not auto-selected.
 wp=load('q219_entry_q218','Q-218/model.py');s1=S.copy();s1[0,1]=encode(float(s1[0,0]),280.);recw=q.q164.forcing(10.,10.,x['day'],x['tstart'])[0]
 b=[Q.copy(),s1.copy(),TD.copy(),y.copy()];status='accepted';detail=None
 try:
  qr,sr,tr,yr,st1=patched_step(wp.phase)(Q,s1,TD,y,x,recw,'sealed',1.)
  detail=dict(surfaceT=st1['soilT'],surfaceL=st1['soilL'],surfaceWater=float(sr[0,0]),pore=st1['phase'].tolist(),toa=float(st1['toa']),evap=float(st1['groundEvap']),deposition=float(st1['groundDep']),massEnergyResidual=st1['res'].tolist())
 except (ValueError,RuntimeError,ArithmeticError) as err:status='rejected';detail=str(err)
 assert all(np.array_equal(v,w) for v,w in zip(b,(Q,s1,TD,y)))
 warm=dict(surfaceEnergyDelta=float(s1[0,1]-S[0,1]),duration=10.,forcing=recw,status=status,result=detail,inputUnchanged=True)
 # More informative holdout: Q208's actual no-source endpoint has 50g/m²
 # of surface water. Same archived atmosphere/pore/dry soil; only declared
 # local surface warming to 280K or mixed 273.16K, separately from any source.
 ar=np.load(D/'Q-208/none.npz');Q0,S0,TD0,y0=[ar['steps_'+k][-1].copy() for k in ('Q','S','TD','y')];x0=x.copy();x0['tstart']=float(ar['records'][-1,1]+ar['records'][-1,0]/2)
 rr=q.q164.forcing(10.,10.,x0['day'],x0['tstart'])[0];hold=[]
 for T0,f0 in ((280.,1.),(TM,.5)):
  ss0=S0.copy();ss0[0,1]=encode(float(S0[0,0]),T0,f0);before=[a.copy() for a in (Q0,ss0,TD0,y0)];status='accepted';detail=None
  try:
   qr,sr,tr,yr,st1=patched_step(wp.phase)(Q0,ss0,TD0,y0,x0,rr,'sealed',1.)
   detail=dict(surfaceT=st1['soilT'],surfaceL=st1['soilL'],surfaceWater=float(sr[0,0]),pore=st1['phase'].tolist(),toa=float(st1['toa']),evap=float(st1['groundEvap']),deposition=float(st1['groundDep']),massEnergyResidual=st1['res'].tolist())
  except (ValueError,RuntimeError,ArithmeticError) as err:status='rejected';detail=str(err)
  assert all(np.array_equal(v,w) for v,w in zip(before,(Q0,ss0,TD0,y0)))
  hold.append(dict(surfaceEnergyDelta=float(ss0[0,1]-S0[0,1]),openingSurfaceT=T0,openingLiquidFraction=f0,duration=10.,forcing=rr,status=status,result=detail,inputUnchanged=True))
 result=dict(coldArchiveSHA=hashlib.sha256((D/'Q-182/sealed.npz').read_bytes()).hexdigest(),coldExactEndpoint=check,warmControl=warm,holdoutArchiveSHA=hashlib.sha256((D/'Q-208/none.npz').read_bytes()).hexdigest(),holdouts=hold,cpuSeconds=time.process_time()-start)
 (P/'entrypoint.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
if __name__=='__main__':main()
