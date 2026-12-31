from model import *
import json, hashlib, numpy as np
from dataclasses import asdict
SKEY=('T','d','w','U','V','C','Vg','pd','pv','P','v','i','l','S','xv')
FKEY=('dt','dd','dw','H','dS','cap','captured','released','frost','dn','kn','r','area','adv','diff')
def sx(s):return [float(s[k]) for k in SKEY]
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def bnk(s):return m.Bank(*(s[k]for k in ('d','w','U','V','C')))
def rec(s):return Receiver(*(s[k]for k in ('d','w','U','V','C')))
def sim(name,a,b,e,K,duration,dt):
 sa,sb=m.phase(a),ph(b);start=(sa,sb);f0=b.frost;t=0.;rows=[];state=[];retries=0;failure=None
 mass0=a.w+total(b);dry0=a.d+b.d;U0=a.U+b.U;fmax=f0
 while t<duration-1e-10:
  sa,sb=m.phase(a),ph(b)
  try:c,_=coeff(sa,sb,e,b.frost)
  except ValueError as ex:failure=str(ex);break
  h=min(duration-t,m.suggested_dt(sa,sb,c,dt,K))
  for n in range(25):
   try:a1,b1,out=step(a,b,e,h,K);break
   except ValueError as ex:
    h*=.5;retries+=1
    if n==24 or h<1e-8:failure=str(ex);break
  if failure:break
  a,b=a1,b1;t+=h
  for rr in out:
   g=rr.get('geom',[0.]*4);rows.append([rr[k]for k in FKEY[:9]]+[rr.get('dn',0.),rr.get('kn',0.)]+g);state.append([sx(rr['A']),sx(rr['B'])]);fmax=max(fmax,rr['frost'])
  assert abs(a.w+total(b)-mass0)<1e-11 and abs(a.d+b.d-dry0)<1e-13 and abs(a.U+b.U-U0)<1e-5
 f=P/(name+'.npz');np.savez_compressed(f,A0=sx(start[0]),B0=sx(start[1]),f0=f0,flux=np.array(rows).reshape(-1,len(FKEY)),state=np.array(state).reshape(-1,2,len(SKEY)))
 g=e.geometry(b.frost);end=(m.phase(a),ph(b));ans=dict(name=name,sleeve=asdict(e),K=K,dt=dt,duration=duration,accepted=t,steps=len(rows)//3,retries=retries,failure=failure,f0=f0,frost=b.frost,maxFrost=fmax,capacity=e.capacity,geometry=g,netWater=total(b)-(start[1]['w']+f0),netDry=b.d-start[1]['d'],Sgain=end[0]['S']+end[1]['S']-start[0]['S']-start[1]['S'],archive=f.name,sha=sha(f),startA=start[0],startB=start[1],endA=end[0],endB=end[1]);print(name,ans['steps'],t,'frost',b.frost,'fill',b.frost/e.capacity if e.capacity else 0.,'water',ans['netWater'],'fail',failure,flush=True);return ans

def main():
 src=json.loads((D/'Q-231/results.json').read_text());rr={x['case']:x for x in src['runs']};runs=[]
 cfg=[('opening-conditional','none',1,0.,False,10.,600.),('opening-conditional','full',1,1.,False,10.,600.),('opening-conditional','full-refined',1,1.,False,1.,600.),('opening-conditional','half',.5,1.,False,10.,600.),('opening-conditional','fast',1,1.,True,10.,600.),('opening-small-radius','small',1,1.,False,10.,600.),('opening-diff-only','diff',.1,1.,False,10.,600.),('mineral-conditional','mineral',1,1.,True,10.,600.),('none-small-radius','none-small',1,1.,True,10.,600.),('warm-wide-proxy','warm-lag',1,1.,False,10.,600.),('warm-wide-proxy','warm-fast',1,1.,True,10.,600.),('warm-wide-proxy','warm-refined',1,1.,False,1.,600.),('warm-wide-proxy','warm-quarter',.25,1.,False,10.,600.)]
 for key,name,frac,p,fast,dt,dur in cfg:
  z=rr[key];e=Sleeve(m.Tube(**z['tube']),frac,p,fast);runs.append(dict(source=key,**sim(name,bnk(z['initialA']),rec(z['initialB']),e,z['K'],dur,dt)))
 z=rr['opening-conditional'];a,b=bnk(z['initialA']),rec(z['initialB']);e=Sleeve(m.Tube(**z['tube']),1.,1.)
 # Dry/undersaturated finite controls: retain only the same actual geometry
 # and dry gas stocks. Explicit state changes, not actual archived history.
 def dry_state(d,V,C,T,w):
  x=q.at(T,d,w,V,0.);return m.Bank(d,w,x['U']+C*T,V,C)
 for name,w in [('dry',0.),('undersaturated',1e-12)]:
  a1=dry_state(a.d,a.V,a.C,215.,w); b1=dry_state(b.d,b.V0,b.C,215.,w);b1=Receiver(b1.d,b1.w,b1.U,b1.V,b1.C)
  # actual dry stocks become unequal pressures when removing ice volume;
  # modest-head gate may reject, instead use equal-pressure finite control
  dB=a1.d*b1.V0/a1.V;b1x=dry_state(dB,b1.V0,b1.C,215.,w);b1=Receiver(b1x.d,b1x.w,b1x.U,b1x.V,b1x.C)
  runs.append(dict(source='explicit dry/low-water control, equal dry pressure',**sim(name,a1,b1,e,0.,60.,10.)))
 # Seed frost by relocating EXISTING ice from the actual receiver's bank.
 # Same initial d,w_total,U,V,C. No new ice or source. Test geometry only.
 for fill in (.5,.95,.99,1.):
  f=e.capacity*fill;seed=replace(b,w=b.w-f,frost=f);assert f<=ph(b)['i'];runs.append(dict(source='relocated actual Q214 receiver ice (not produced by vent)',**sim('seed-'+str(fill),a,seed,e,z['K'],60.,1.)))
 # No heat supplied by any run; K=0 drops inherited internal thermal path,
 # leaving only upstream sensible + latent energy carried with mass.
 runs.append(dict(source='opening-conditional K=0 sensitivity',**sim('no-conduction',a,b,e,0.,600.,10.)))
 (P/'results.json').write_text(json.dumps(dict(stateKeys=SKEY,fluxKeys=FKEY,sourceSHA=sha(D/'Q-231/results.json'),scope='conditional wall geometry and retention, no actual kinetics',runs=runs),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
