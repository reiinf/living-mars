"""Finite wall release through exact saturation; no time-varying external heat."""
from run import *
def main():
 p=P/'results.json';data=json.loads(p.read_text());src=json.loads((D/'Q-237/results.json').read_text());z=next(x for x in src['runs']if x['name']=='full');a,base,e=get(z,alpha=1.);T=f.ph(base)['T'];ice=e.capacity*.1;V=base.V0-ice/RI;pd=base.d*m.R*T/V;rows=[]
 for eps in (0.,1e-12,1e-9,1e-6,1e-3,.1):
  # Exact synthetic finite undersaturated gas at same T,d,V,C. Only the
  # initial water/enthalpy vary between independent controls, never during
  # a control. At epsilon=0 exact saturation, no phase imbalance.
  pv=brentq(lambda p:p-(1-eps)*m.q225.p_eq(T,pd+p,0.),0.,1000.,xtol=1e-13);w=pv*V/(RV*T);u=base.C*T+base.d*(CP-m.R)*T+w*(old.hv(T)-RV*T)+ice*f.ui(T);b=f.Receiver(base.d,w,u,base.V0,base.C,ice);s=f.ph(b);b1,rr=release(b,e,1.);s1=f.ph(b1);rows.append(dict(relativeDeficit=eps,start=s,end=s1,initialFrost=ice,finalFrost=b1.frost,record=rr));print(eps,rr['deficit0'],rr['released'],rr['dS'])
 data['finiteReleaseThreshold']=rows
 # Subsecond independent collision-limit release from the old retained
 # 35.6%-filled warm endpoint. This is NOT a measured physical reopening
 # time: gas-film resistance and actual exposure are unmeasured.
 j=json.loads((D/'Q-243/results.json').read_text());z=next(x for x in j['runs']if x['name']=='warm-next2sol');s0=z['endB'];ice=z['finalFrost'];b=f.Receiver(s0['d'],s0['w'],s0['U'],s0['V']+ice/RI,s0['C'],ice);old_cfg=z['sleeve'];e=Policy(f.Sleeve(m.Tube(**old_cfg['tube']),old_cfg['fraction'],1.,False),1.,False);s=f.ph(b);out=[]
 for dt in (.001,.01,.1,1.):
  b1,rr=release(b,e,dt);out.append(dict(dt=dt,start=s,end=f.ph(b1),initialFrost=ice,finalFrost=b1.frost,record=rr));print('collision-only',dt,rr['released'],b1.frost)
 data['collisionClock']=out
 # Explicit refusal at actual-stock 99% ideal coating and the old Q225
 # low-pressure non-dilute counterfactual. No transaction is committed.
 a,b,e=get(next(x for x in src['runs']if x['name']=='full'),alpha=1.);ice=e.capacity*.99;seed=replace(b,w=b.w-ice,frost=ice);guards=[]
 try:f.coeff(m.phase(a),f.ph(seed),e.sleeve,ice)
 except ValueError as ex:guards.append(dict(case='Q214 existing ice relocated 99%',failure=str(ex)))
 else:raise AssertionError('99% must fail continuum')
 q225=json.loads((D/'Q-225/results.json').read_text());lo=next(x['state']for x in q225['releases']if x['mode']=='reversible'and x['P']==636.);wide=replace(e.sleeve,tube=replace(e.sleeve.tube,wideProxy=True))
 try:f.coeff(lo,lo,wide,0.)
 except ValueError as ex:guards.append(dict(case='Q225 636Pa nondilute expanded counterfactual',failure=str(ex),pressure=lo['P'],xvap=lo['xv']))
 else:raise AssertionError('low P vapor must fail Q231 guard')
 data['guardControls']=guards;data['sourceQ225SHA']=sha(D/'Q-225/results.json');p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
