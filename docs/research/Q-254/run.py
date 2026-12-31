import model as x
import archive
import json,numpy as np,math,hashlib
P=x.P;D=x.D
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def sim(name,s,e,horizon,dt,meta):
 n=x.Network(s,e);U=n.U0.copy();T,S,a,b=n.state(U);U0=U.copy();T0=T.copy();S0=S.copy();A0=a;B0=b;rows=[];t=0.;peakA=a['T'];peakL=a['l'];peakB=b['T'];fail=None;first=None;frozen=None;lastL=a['l'];mint=1e30;maxE=0.
 modes=n.modes()
 if dt>modes['pairCsumMaxDt']*.5:raise ValueError('initial explicit step too coarse')
 while t<horizon-1e-8:
  h=min(dt,horizon-t)
  try:z,T1,S1,a1,b1,F=n.step(U,T,S,h)
  except ValueError as ex:fail=str(ex);break
  ds=float(sum(S1-S));mint=min(mint,ds);U,T,S,a,b=z,T1,S1,a1,b1;t+=h
  peakA=max(peakA,a['T']);peakL=max(peakL,a['l']);peakB=max(peakB,b['T']);maxE=max(maxE,abs(float(sum(U)-sum(U0))))
  if first is None and a['l']>0 and lastL==0:first=t
  if frozen is None and a['l']==0 and lastL>0:frozen=t
  lastL=a['l']
  rows.append([t,h,a['l'],b['l'],a['v'],b['v'],*U,*T,*S,*F])
 f=P/(name+'.npz');N=len(U);np.savez_compressed(f,U0=U0,T0=T0,S0=S0,rows=np.array(rows).reshape(-1,6+3*N+len(e)))
 if f.stat().st_size>890000:raise ValueError('archive size')
 r=dict(name=name,meta=meta,source=s,edges=e,horizon=horizon,dt=dt,accepted=t,steps=len(rows),failure=fail,firstMelt=first,firstFreeze=frozen,peakPoreT=peakA,peakPoreL=peakL,peakReceiverT=peakB,openingA=A0,openingB=B0,closingA=a,closingB=b,finalU=U.tolist(),finalT=T.tolist(),totalEntropyGain=float(sum(S-S0)),minStepEntropy=mint if rows else 0.,maxEnergyErr=maxE,linearModes=modes,archive=f.name,sha=sha(f))
 print(name,len(rows),'accepted sols',t/x.SOL,'peak pore',peakA,'liquid',peakL,'failure',fail,flush=True)
 return r
def pair(a,b):
 return dict(pore={k:a[k]for k in ('d','w','U','V','C')},receiver={k:b[k]for k in ('d','w','U','V','C')},soilC=[],soilT=[],sourceC=[],sourceT=[])
def main():
 aud=archive.audit();j=json.load(open(D/'Q-248/results.json'));s={a['name']:a for a in j['cases']};q231=json.load(open(D/'Q-231/results.json'));q243=json.load(open(D/'Q-243/results.json'));out=[]
 # actual cold pair heat-only approximation of Q243 (gas/frost exchange excluded).
 u=next(r for r in q243['runs']if r['name']=='opening-1sol')
 print('q243 keys',list(u),flush=True)
 # Q231 exact warm heat-only prior, same explicit pair operator / timestep.
 a,b=q231['warm']['initialA'],q231['warm']['initialB'];K=q231['warm']['thermal']['K']
 out.append(sim('warm-pair-prior',pair(a,b),[(0,1,K)],6*x.SOL,600.,dict(scope='exact warm Q231 heat-only control')))
 # Cold actual opening Q231 sealed heat-only from Q214/Q243 initial inventory,
 # likewise mineral and none actual Q208 final.
 for key in ('q214-opening','q208-mineral','q208-none'):
  a=q231['banks'][key]['openingA'];b=q231['banks'][key]['openingB']
  out.append(sim(key+'-pair',pair(a,b),[(0,1,K)],x.SOL,600.,dict(scope='cold finite pair; compare Q243 with actual gas transfers excluded')))
 # Exact genesis for all placements before heating; no later source moves.
 g=s['genesis'];dur=2408950.
 for index,name in [(0,'shallow'),(2,'middle'),(4,'deep')]:
  for dt in (1800.,900.):
   out.append(sim('genesis-'+name+('-fine'if dt==900 else ''),g,x.edges(g,index),dur,dt,dict(index=index,khot=.041,ksoil=.030312493036990663,scope='same source, alternate initial placement, closed heat-only')))
 # Prior measured interval only; keep same genesis shallow/deep, separate hot
 # conductor proxy and whole soil-conductance stress. No new heat.
 for idx,name,kh,ks in [(0,'shallow-hot037',.037,.030312493036990663),(4,'deep-hot037',.037,.030312493036990663),(0,'shallow-soil037',.041,.037),(4,'deep-soil041',.041,.041)]:
  out.append(sim('genesis-'+name,g,x.edges(g,idx,kh,ks),dur,1800.,dict(index=idx,khot=kh,ksoil=ks,scope='separate conditional existing conductivity range')))
 # Same finite conductance as normal source, but nonphysical bypass is contrast.
 out.append(sim('genesis-bypass',g,x.edges(g,0,bypass=True),dur,900.,dict(index=0,scope='artificial pore edge, not geologic route')))
 # Archived cold late starts only at their original location; no source move.
 for name in ('shallow-final','middle-final','deep-final','no-source-final'):
  a=s[name];idx=a['location'];out.append(sim(name,a,x.edges(a,idx),dur,1800.,dict(index=idx,scope='closed relaxation of fixed late archive, no new event')))
 res=dict(archiveAudit=aud,runs=out,sourceSHA={i:sha(D/i)for i in ('Q-248/results.json','Q-231/results.json','Q-243/results.json')},scope='all new network paths are finite closed heat-only stresses; no atmosphere, no source changes after start, no IX')
 json.dump(res,open(P/'results.json','w'),separators=(',',':'),allow_nan=False)
if __name__=='__main__':main()
