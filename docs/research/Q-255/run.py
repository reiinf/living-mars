from model import *
import json, hashlib, numpy as np
from dataclasses import asdict
SKEY=('T','d','w','U','V','C','Vg','pd','pv','P','v','i','l','S','xv')
FKEY=('dt','dd','dw','H','dS','cap','captured','released','frost','dn','k','rootResidual','kn','r','areaFraction','adv','diff','rate','budget','deficit0','deficit1','startRate')
PKEY=('Ai','Ag','L','r','D12','Dk','beta','eta','K','G','xeq','xbulk','xeff','gap','rate','filmRate','alphaEqual')
SOL=88775.
def sx(s):return [float(s[k])for k in SKEY]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def get(z,geometry='axial',alphaC=1.,alphaR=1.,kn=True,binary='wallace',end=False):
 sa,sb=(z['endA'],z['endB'])if end else (z['startA'],z['startB']);ice=z['finalFrost']if end else z['f0'];a=m.Bank(*(sa[k]for k in ('d','w','U','V','C')));b=f.Receiver(sb['d'],sb['w'],sb['U'],sb['V']+ice/RI,sb['C'],ice);old=z['policy']['sleeve']if 'policy'in z else z['sleeve'];tube=m.Tube(**old['tube']);e=Policy(f.Sleeve(tube,old['fraction'],1.,False),geometry,alphaC,alphaR,kn,binary);return a,b,e

def sim(name,a,b,e,K,duration,dt):
 sa,sb=m.phase(a),f.ph(b);start=(sa,sb);f0=b.frost;t=0.;rows=[];states=[];film=[];retries=0;failure=None;W0=a.w+f.total(b);d0=a.d+b.d;U0=a.U+b.U;fmax=f0;gross=lost=0.;freeze=None;cleared=None;checkpoints=[]
 while t<duration-1e-8:
  sa,sb=m.phase(a),f.ph(b);hh=min(duration-t,dt)
  try:f.coeff(sa,sb,e.sleeve,b.frost)
  except ValueError as ex:failure=str(ex);break
  for n in range(28):
   try:a1,b1,out=step(a,b,e,hh,K);break
   except ValueError as ex:
    hh*=.5;retries+=1
    if n==27 or hh<1e-6:failure=str(ex);break
  if failure:break
  a,b=a1,b1;t+=hh
  for rr in out:
   rows.append([rr[k]for k in FKEY[:13]]+rr['geom']+[rr.get(k,0.)for k in FKEY[17:]]);states.append([sx(rr['A']),sx(rr['B'])]);fmax=max(fmax,rr['frost']);gross+=rr['captured'];lost+=rr['released'];pp=np.zeros((2,len(PKEY)));assert len(rr['paths'])<=2
   for ii,path in enumerate(rr['paths']):pp[ii]=[path[k]if path[k]is not None else -1. for k in PKEY]
   film.append(pp)
  sa,sb=out[-1]['A'],out[-1]['B'];assert abs(a.w+f.total(b)-W0)<2e-10 and abs(a.d+b.d-d0)<2e-13 and abs(a.U+b.U-U0)<3e-5
  if freeze is None and start[0]['l']>0 and sa['l']==0:freeze=t
  if cleared is None and fmax>0 and b.frost==0:cleared=t
  if not checkpoints or t-checkpoints[-1]['t']>=SOL/8 or t==duration:checkpoints.append(dict(t=t,frost=b.frost,Tp=sa['T'],Tb=sb['T'],dP=sa['P']-sb['P'],dx=sa['xv']-sb['xv'],poreLiquid=sa['l']))
  if len(rows)>16000:failure='archive budget (not physical stop)';break
 rows=np.array(rows).reshape(-1,len(FKEY));states=np.array(states).reshape(-1,2,len(SKEY));film=np.array(film).reshape(-1,2,len(PKEY));files=[]
 for lo in range(0,max(1,len(rows)),800):
  hi=min(len(rows),lo+800);A0,B0=(sx(start[0]),sx(start[1]))if lo==0 else states[lo-1];ice=f0 if lo==0 else rows[lo-1,8];p=P/f'{name}-{lo//800:02}.npz';np.savez_compressed(p,A0=A0,B0=B0,f0=ice,flux=rows[lo:hi],state=states[lo:hi],film=film[lo:hi]);files.append(dict(name=p.name,sha=sha(p),start=lo,end=hi));assert p.stat().st_size<900000
 sa,sb=m.phase(a),f.ph(b);ans=dict(name=name,policy=asdict(e),startA=start[0],startB=start[1],endA=sa,endB=sb,f0=f0,finalFrost=b.frost,maxFrost=fmax,capturedGross=gross,releasedGross=lost,capacity=e.capacity,geometry=e.sleeve.geometry(b.frost),K=K,dt=dt,duration=duration,accepted=t,steps=len(rows)//4,retries=retries,failure=failure,netWater=f.total(b)-(start[1]['w']+f0),netDry=b.d-start[1]['d'],Sgain=sa['S']+sb['S']-start[0]['S']-start[1]['S'],firstAllFrozen=freeze,firstClearAfterFrost=cleared,checkpoints=checkpoints,files=files);print(name,'sec',t,'steps',ans['steps'],'frost',b.frost,'max',fmax,'capture',gross,'release',lost,'T',sa['T'],sb['T'],'failure',failure,flush=True);return ans

def main():
 p=json.loads((D/'Q-249/results.json').read_text());rr={z['name']:z for z in p['runs']};runs=[]
 # Same initial finite Q249 stocks. Cold 1 sol+600, warm 5sol+600.
 cfg=[('cold-lag','cold-radial','radial',1.,1.,True,'wallace',600.,SOL+600),('cold-lag','cold-axial','axial',1.,1.,True,'wallace',600.,SOL+600),('cold-lag','cold-axial-refined','axial',1.,1.,True,'wallace',300.,SOL+600),('mineral-lag','mineral-axial','axial',1.,1.,True,'wallace',600.,SOL+600),('none-lag','none-axial','axial',1.,1.,True,'wallace',600.,SOL+600),('warm-lag','warm-radial','radial',1.,1.,True,'wallace',900.,5*SOL+600),('warm-lag','warm-axial','axial',1.,1.,True,'wallace',900.,5*SOL+600),('warm-lag','warm-axial-refined','axial',1.,1.,True,'wallace',450.,5*SOL+600),('warm-lag','warm-axial-lag','axial',1.,0.,True,'wallace',900.,5*SOL+600),('warm-lag','warm-nofilm','nofilm',1.,1.,True,'wallace',900.,5*SOL+600),('warm-lag','warm-axial-altbinary','axial',1.,1.,True,'boynton',900.,5*SOL+600),('equilibrium-false','eq-empty','axial',1.,1.,True,'wallace',600.,SOL),('equilibrium-true','eq-seeded','axial',1.,1.,True,'wallace',600.,SOL)]
 for key,name,geo,ac,ar,kn,bi,dt,duration in cfg:
  z=rr[key];a,b,e=get(z,geo,ac,ar,kn,bi);runs.append(dict(source=key,checkpoint='Q249-start',**sim(name,a,b,e,z['K'],duration,dt)))
 # Same formerly retained Q243 warm endpoint already used as Q249 reopen
 # opening. Use it without making any new frost or heat.
 z=rr['reopen-none'];
 for geo,dt,duration,name in [('nofilm',1.,600.,'reopen-nofilm'),('radial',10.,600.,'reopen-radial'),('radial',1.,600.,'reopen-radial-refined'),('axial',10.,600.,'reopen-axial'),('axial',1.,600.,'reopen-axial-refined'),('axial',600.,SOL,'reopen-axial-1sol'),('axial',300.,SOL,'reopen-axial-1sol-refined')]:
  a,b,e=get(z,geo);runs.append(dict(source='reopen-none',checkpoint='Q249-start',**sim(name,a,b,e,z['K'],duration,dt)))
 (P/'results.json').write_text(json.dumps(dict(sourceQ249SHA=sha(D/'Q-249/results.json'),stateKeys=SKEY,fluxKeys=FKEY,pathKeys=PKEY,solSeconds=SOL,runs=runs),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
