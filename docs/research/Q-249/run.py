from model import *
import json, hashlib, numpy as np
from dataclasses import asdict
SKEY=('T','d','w','U','V','C','Vg','pd','pv','P','v','i','l','S','xv')
FKEY=('dt','dd','dw','H','dS','cap','captured','released','frost','dn','k','rootResidual','kn','r','areaFraction','adv','diff','wallArea','deficit0','deficit1','wallRate')
SOL=88775.
def sx(s):return [float(s[k])for k in SKEY]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def get(z,alpha=0.,fast=False,trap=1.):
 sa,sb=z['startA'],z['startB'];ice=z['f0'];a=m.Bank(*(sa[k]for k in ('d','w','U','V','C')));b=f.Receiver(sb['d'],sb['w'],sb['U'],sb['V']+ice/RI,sb['C'],ice);old=z['sleeve'];tube=m.Tube(**old['tube']);e=Policy(f.Sleeve(tube,old['fraction'],trap,False),alpha,fast);return a,b,e

def sim(name,a,b,e,K,duration,dt):
 sa,sb=m.phase(a),f.ph(b);start=(sa,sb);f0=b.frost;t=0.;rows=[];states=[];retries=0;failure=None;W0=a.w+f.total(b);d0=a.d+b.d;U0=a.U+b.U;fmax=f0;gross=lost=0.;freeze=None;cleared=None;checkpoints=[]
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
   rows.append([rr[k]for k in FKEY[:13]]+rr['geom']+[rr.get('area',0.),rr.get('deficit0',0.),rr.get('deficit1',0.),rr.get('rate',0.)]);states.append([sx(rr['A']),sx(rr['B'])]);fmax=max(fmax,rr['frost']);gross+=rr['captured'];lost+=rr['released']
  sa,sb=out[-1]['A'],out[-1]['B'];assert abs(a.w+f.total(b)-W0)<2e-10 and abs(a.d+b.d-d0)<2e-13 and abs(a.U+b.U-U0)<3e-5
  if freeze is None and start[0]['l']>0 and sa['l']==0:freeze=t
  if cleared is None and fmax>0 and b.frost==0:cleared=t
  if not checkpoints or t-checkpoints[-1]['t']>=SOL/8 or t==duration:checkpoints.append(dict(t=t,frost=b.frost,Tp=sa['T'],Tb=sb['T'],dP=sa['P']-sb['P'],dx=sa['xv']-sb['xv'],poreLiquid=sa['l']))
  if len(rows)>16000:failure='archive budget (not physical stop)';break
 rows=np.array(rows).reshape(-1,len(FKEY));states=np.array(states).reshape(-1,2,len(SKEY));files=[]
 for lo in range(0,max(1,len(rows)),800):
  hi=min(len(rows),lo+800);A0,B0=(sx(start[0]),sx(start[1]))if lo==0 else states[lo-1];ice=f0 if lo==0 else rows[lo-1,8];p=P/f'{name}-{lo//800:02}.npz';np.savez_compressed(p,A0=A0,B0=B0,f0=ice,flux=rows[lo:hi],state=states[lo:hi]);files.append(dict(name=p.name,sha=sha(p),start=lo,end=hi));assert p.stat().st_size<900000
 sa,sb=m.phase(a),f.ph(b);ans=dict(name=name,policy=asdict(e),startA=start[0],startB=start[1],endA=sa,endB=sb,f0=f0,finalFrost=b.frost,maxFrost=fmax,capturedGross=gross,releasedGross=lost,capacity=e.capacity,geometry=e.sleeve.geometry(b.frost),K=K,dt=dt,duration=duration,accepted=t,steps=len(rows)//4,retries=retries,failure=failure,netWater=f.total(b)-(start[1]['w']+f0),netDry=b.d-start[1]['d'],Sgain=sa['S']+sb['S']-start[0]['S']-start[1]['S'],firstAllFrozen=freeze,firstClearAfterFrost=cleared,checkpoints=checkpoints,files=files);print(name,'sec',t,'steps',ans['steps'],'frost',b.frost,'max',fmax,'capture',gross,'release',lost,'T',sa['T'],sb['T'],'failure',failure,flush=True);return ans

def eq_split(rr,bs,seed):
 z=rr['full'];a,b,e=get(z,alpha=1.);g=next(x for x in bs['cases']if x['name']=='opening-1sol')['fullyMixedFiniteEquilibrium'];V=a.V+b.V0;t=g['T'];C=a.C+b.C;ratio=a.V/V;assert abs(V-g['V'])<2e-12;Ugas=g['U']-C*t
 aa=m.Bank(g['d']*ratio,g['w']*ratio,Ugas*ratio+a.C*t,a.V,a.C);bb=f.Receiver(g['d']*(1-ratio),g['w']*(1-ratio)-seed,Ugas*(1-ratio)+b.C*t,b.V0,b.C,seed);return aa,bb,e

def threshold_control(e,sa,sb):
 eq=xe(sb);out=[]
 for eps in (-1e-3,-1e-6,-1e-9,0.,1e-9,1e-6,1e-3):
  x=eq*(1+eps);A=dict(sa,xv=x);B=dict(sb,xv=.1*eq);n=1e-7;dd=n*(1-x)*m.MD;dw=n*x*m.MW;df=1e-7*(x-B['xv'])*m.MW;ac=capture_limit(A,B,e,'adv',dd,dw);dc=capture_limit(A,B,e,'diff',-df*m.MD/m.MW,df);out.append(dict(relativeAffinity=eps,x=x,xEq=eq,receiverX=B['xv'],advWater=dw,advCapture=ac,diffWater=df,diffCapture=dc))
 return out

def main():
 r=json.loads((D/'Q-237/results.json').read_text());rr={z['name']:z for z in r['runs']};p=json.loads((D/'Q-243/results.json').read_text());pp={z['name']:z for z in p['runs']};bs=json.loads((D/'Q-243/bounds.json').read_text());runs=[]
 # 1sol+600 / 5sol+600 match total Q243 elapsed from same Q237 opening.
 cfg=[('full','cold-lag',0.,False,1.,600.,SOL+600),('full','cold-collision',1.,False,1.,600.,SOL+600),('full','cold-collision-refined',1.,False,1.,300.,SOL+600),('full','cold-fast',0.,True,1.,600.,SOL+600),('mineral','mineral-collision',1.,False,1.,600.,SOL+600),('none-small','none-collision',1.,False,1.,600.,SOL+600),('warm-lag','warm-lag',0.,False,1.,900.,5*SOL+600),('warm-lag','warm-lag-refined',0.,False,1.,450.,5*SOL+600),('warm-lag','warm-collision',1.,False,1.,900.,5*SOL+600),('warm-lag','warm-collision-refined',1.,False,1.,450.,5*SOL+600),('warm-lag','warm-fast',0.,True,1.,900.,5*SOL+600)]
 for key,name,alpha,fast,trap,dt,duration in cfg:
  z=rr[key];a,b,e=get(z,alpha,fast,trap);runs.append(dict(source=key,checkpoint='Q237-start',**sim(name,a,b,e,z['K'],duration,dt)))
 for seed in (0.,rr['full']['capacity']*.5):
  a,b,e=eq_split(rr,bs,seed);runs.append(dict(source='exact mixed finite Q243 equilibrium repartition, no extra mass/U',checkpoint='control',**sim('equilibrium-'+str(bool(seed)).lower(),a,b,e,rr['full']['K'],SOL,600.)))
 # Start at the formerly discontinuous Q243 warm 35.6%-filled endpoint:
 # switch only contact policy to distinguish kinetic reopening from heating.
 z=pp['warm-next2sol'];sa,sb,ice=z['endA'],z['endB'],z['finalFrost'];a=m.Bank(*(sa[k]for k in ('d','w','U','V','C')));b=f.Receiver(sb['d'],sb['w'],sb['U'],sb['V']+ice/RI,sb['C'],ice);old=z['sleeve'];s=f.Sleeve(m.Tube(**old['tube']),old['fraction'],1.,False)
 for alpha,fast,name,dt in [(0.,False,'reopen-none',10.),(1.,False,'reopen-collision',10.),(1.,False,'reopen-collision-refined',1.),(0.,True,'reopen-fast',10.)]:
  runs.append(dict(source='warm-next2sol',checkpoint='Q243-end',**sim(name,a,b,Policy(s,alpha,fast),z['K'],600.,dt)))
 a,b,e=get(rr['full']);threshold=threshold_control(e,m.phase(a),f.ph(b))
 (P/'results.json').write_text(json.dumps(dict(sourceQ237SHA=sha(D/'Q-237/results.json'),sourceQ243SHA=sha(D/'Q-243/results.json'),sourceBoundsSHA=sha(D/'Q-243/bounds.json'),stateKeys=SKEY,fluxKeys=FKEY,eps=EPS,solSeconds=SOL,threshold=threshold,runs=runs),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
