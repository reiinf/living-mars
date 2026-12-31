from model import *
import json, hashlib, numpy as np
from dataclasses import asdict
SKEY=('T','d','w','U','V','C','Vg','pd','pv','P','v','i','l','S','xv')
FKEY=('dt','dd','dw','H','dS','cap','captured','released','frost','dn','k','rootResidual','kn','r','area','adv','diff')
SOL=88775.
def sx(s):return [float(s[k])for k in SKEY]
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def get(z,end=True):
 sa=z['endA']if end else z['startA'];sb=z['endB']if end else z['startB'];ice=z['frost']if end else z['f0'];a=m.Bank(*(sa[k]for k in ('d','w','U','V','C')));b=f.Receiver(sb['d'],sb['w'],sb['U'],sb['V']+ice/RI,sb['C'],ice);t=z['sleeve'];e=f.Sleeve(m.Tube(**t['tube']),t['fraction'],t['trap'],t['fast']);return a,b,e

def sim(name,a,b,e,K,duration,dt):
 sa,sb=m.phase(a),f.ph(b);start=(sa,sb);f0=b.frost;t=0.;rows=[];states=[];retries=0;failure=None;W0=a.w+f.total(b);d0=a.d+b.d;U0=a.U+b.U;fmax=f0;gross=0.;released=0.;checkpoints=[];firstFreeze=None;firstReopen=None
 while t<duration-1e-8:
  sa,sb=m.phase(a),f.ph(b);h=min(duration-t,dt)
  try:f.coeff(sa,sb,e,b.frost)
  except ValueError as ex:failure=str(ex);break
  for n in range(28):
   try:a1,b1,out=step(a,b,e,h,K);break
   except ValueError as ex:
    h*=.5;retries+=1
    if n==27 or h<1e-6:failure=str(ex);break
  if failure:break
  a,b=a1,b1;t+=h
  for rr in out:
   rows.append([rr[k]for k in FKEY[:13]]+rr['geom']);states.append([sx(rr['A']),sx(rr['B'])]);fmax=max(fmax,rr['frost']);gross+=rr['captured'];released+=rr['released']
  sa,sb=out[-1]['A'],out[-1]['B'];assert abs(a.w+f.total(b)-W0)<2e-10 and abs(a.d+b.d-d0)<2e-13 and abs(a.U+b.U-U0)<3e-5
  if firstFreeze is None and start[0]['l']>0 and sa['l']==0:firstFreeze=t
  if firstReopen is None and fmax>0 and b.frost==0:firstReopen=t
  if not checkpoints or t-checkpoints[-1]['t']>=SOL/8 or t==duration:checkpoints.append(dict(t=t,frost=b.frost,Tp=sa['T'],Tb=sb['T'],dP=sa['P']-sb['P'],dx=sa['xv']-sb['xv'],poreLiquid=sa['l']))
  if len(rows)>12000:failure='archive step budget (not physical stop)';break
 # Chunk archive independently if >600KB desired; each file stores identical
 # initial state of its own fragment through carried previous step.
 rows=np.array(rows).reshape(-1,len(FKEY));states=np.array(states).reshape(-1,2,len(SKEY));files=[]
 for lo in range(0,max(1,len(rows)),900):
  hi=min(len(rows),lo+900);A0,B0=(sx(start[0]),sx(start[1]))if lo==0 else states[lo-1];ice=f0 if lo==0 else rows[lo-1,8];p=P/f'{name}-{lo//900:02}.npz';np.savez_compressed(p,A0=A0,B0=B0,f0=ice,flux=rows[lo:hi],state=states[lo:hi]);files.append(dict(name=p.name,sha=sha(p),start=lo,end=hi));assert p.stat().st_size<900000
 sa,sb=m.phase(a),f.ph(b);bound=dict(totalWater=W0,donorWater=start[0]['w'],initialPoreVapor=start[0]['v'],initialReceiverTotalWater=start[1]['w']+f0,maxFrostFromGlobalMass=min(e.capacity,W0),maxFrostFromOneWayNetDonor=min(e.capacity,f0+start[0]['w']),condensedIceIsNotVaporInventory=True)
 ans=dict(name=name,sleeve=asdict(e),startA=start[0],startB=start[1],endA=sa,endB=sb,f0=f0,finalFrost=b.frost,maxFrost=fmax,capturedGross=gross,releasedGross=released,capacity=e.capacity,geometry=e.geometry(b.frost),K=K,dt=dt,duration=duration,accepted=t,steps=len(rows)//3,retries=retries,failure=failure,netWater=f.total(b)-(start[1]['w']+f0),netDry=b.d-start[1]['d'],Sgain=sa['S']+sb['S']-start[0]['S']-start[1]['S'],firstAllFrozen=firstFreeze,firstClearAfterFrost=firstReopen,bounds=bound,checkpoints=checkpoints,files=files);print(name,'secs',t,'steps',ans['steps'],'frost',b.frost,'max',fmax,'netWater',ans['netWater'],'T',sa['T'],sb['T'],'failure',failure,flush=True);return ans

def main():
 r=json.loads((D/'Q-237/results.json').read_text());rr={z['name']:z for z in r['runs']};runs=[]
 # 600 s overlap from opening, then exact Q237 endpoint continuations.
 cfg=[('full','overlap',False,1.,600.),('full','opening-1sol',True,600.,SOL),('full','opening-1sol-refined',True,300.,SOL),('fast','opening-fast',True,600.,SOL),('mineral','mineral-1sol',True,600.,SOL),('none-small','none-1sol',True,600.,SOL),('no-conduction','opening-insulated',True,600.,SOL),('warm-lag','warm-3sol',True,900.,3*SOL),('warm-lag','warm-3sol-refined',True,450.,3*SOL),('warm-fast','warm-fast-3sol',True,900.,3*SOL),('seed-0.95','seed-1sol',True,600.,SOL),('seed-1.0','sealed-1sol',True,600.,SOL)]
 for key,name,end,dt,duration in cfg:
  z=rr[key];a,b,e=get(z,end);runs.append(dict(source=key,checkpoint='end'if end else 'start',**sim(name,a,b,e,z['K'],duration,dt)))
 (P/'results.json').write_text(json.dumps(dict(sourceSHA=sha(D/'Q-237/results.json'),stateKeys=SKEY,fluxKeys=FKEY,solSeconds=SOL,runs=runs),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
