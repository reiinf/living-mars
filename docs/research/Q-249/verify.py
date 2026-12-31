"""Independent archive replay of affinity, flux, U/S, finite geometry, root."""
from model import *
import json,numpy as np,hashlib
from collections import defaultdict
N=0;worst=defaultdict(float);minDS=math.inf
def ck(ok,label):
 global N;N+=1
 if not ok:raise AssertionError(label)
def near(a,b,t,label):
 er=abs(float(a)-float(b));worst[label]=max(worst[label],er);ck(er<=t,(label,a,b,er,t))
def sh(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def eos(x,ice):
 T,d,w,U,V,C,Vg,pd,pv,P0,v,i,l,S,xv=map(float,x);R,RV,CP,CPV,PR=m.R,m.RV,m.CP,m.CPV,m.PR
 ck(min(d,w,V,Vg,pd,v,i,l,ice)>=0,'positive');near(w,v+i+l,1e-12,'phase mass');near(V,Vg+i/RI+l/q.old.RL,2e-12,'volume');near(pd,d*R*T/Vg,2e-7,'dry gas EOS');near(pv,v*RV*T/Vg,2e-8,'vapor EOS');near(P0,pv+pd,2e-8,'pressure');near(xv,pv/P0,1e-12,'water mole fraction')
 u=C*T+d*(CP-R)*T+v*(old.hv(T)-RV*T)+(i+ice)*(old.hc(T,'ice')-PR/RI)+l*(old.hc(T,'liquid')-PR/q.old.RL)
 def sv(p):return CPV*math.log(T/TM)-RV*math.log(p/PR)
 def sc(kind):
  log=old.logi(T) if kind=='ice' else old.logl(T)+old.SHIFT
  return CPV*math.log(T/TM)-RV*(log-math.log(PR))-(old.hv(T)-old.hc(T,kind))/T
 ent=C*math.log(T/TM)+d*(CP*math.log(T/TM)-R*math.log(pd/PR))+(v*sv(pv)if v else 0)+(i+ice)*sc('ice')+l*sc('liquid');near(U,u,3e-5,'energy EOS');near(S,ent,3e-8,'entropy EOS')
 if i>0:near(math.log(pv)-old.logi(T)-(P0-PR)/(RI*RV*T),0.,1e-8,'ice sat')
 if l>0:near(math.log(pv)-old.logl(T)-old.SHIFT-(P0-PR)/(q.old.RL*RV*T),0.,1e-8,'liquid sat')
 if ice>0:ck(T<TM-.02,'frost pure ice T domain')
def sat(B):return math.exp(old.logi(B[0])+(B[9]-m.PR)/(RI*m.RV*B[0]))
def df(B,eps):
 p=sat(B);return max(0.,p-B[8]-eps*max(p,B[8]))
def main():
 global minDS
 r=json.loads((P/'results.json').read_text());q237=json.loads((D/'Q-237/results.json').read_text());q243=json.loads((D/'Q-243/results.json').read_text());bounds=json.loads((D/'Q-243/bounds.json').read_text());ck(r['sourceQ237SHA']==sh(D/'Q-237/results.json')and r['sourceQ243SHA']==sh(D/'Q-243/results.json')and r['sourceBoundsSHA']==sh(D/'Q-243/bounds.json'),'source hashes');rs={z['name']:z for z in q237['runs']};os={z['name']:z for z in q243['runs']};runs={z['name']:z for z in r['runs']};eps=r['eps'];eq=next(x for x in bounds['cases']if x['name']=='opening-1sol')['fullyMixedFiniteEquilibrium']
 for name,z in runs.items():
  policy=z['policy'];e=policy['sleeve'];t=e['tube'];alpha=policy['alpha'];fast=policy['fast'];cap=RI*t['count']*math.pi*t['r']**2*t['L']*e['fraction'];near(cap,z['capacity'],1e-20,'sleeve capacity');A=B=None;ic=0.;sec=0.;gross=lostgross=0.;maxf=0.;nsteps=0;V0=W0=U0=d0=0.
  for file in z['files']:
   p=P/file['name'];ck(sh(p)==file['sha'],'archive SHA');a=np.load(p);A0,B0,i0=a['A0'],a['B0'],float(a['f0']);ck(file['end']-file['start']==len(a['flux']),'archive length')
   if A is None:
    if z['checkpoint'] in ('Q237-start','Q243-end'):
     end=z['checkpoint']=='Q243-end';s=os[z['source']]if end else rs[z['source']];k=r['stateKeys'];key='end'if end else 'start';origA=np.array([s[key+'A'][x]for x in k]);origB=np.array([s[key+'B'][x]for x in k]);ck(np.max(np.abs(A0-origA))<1e-5,'source A checkpoint');ck(np.max(np.abs(B0-origB))<1e-5,'source B checkpoint');near(i0,s['finalFrost']if end else s['f0'],1e-18,'source frost')
    else:
     near(A0[2]+B0[2]+i0,eq['w'],1e-12,'equilibrium control exact water');near(A0[1]+B0[1],eq['d'],1e-14,'equilibrium exact dry');near(A0[3]+B0[3],eq['U'],3e-5,'equilibrium exact energy');near(A0[4]+B0[4]+i0/RI,eq['V'],2e-12,'equilibrium exact volume');near(A0[0],B0[0],1e-10,'isothermal');near(A0[9],B0[9],1e-7,'isobaric');near(A0[14],B0[14],1e-12,'equal chemical gas composition')
    A,B,ic=A0,B0,i0;W0=A[2]+B[2]+ic;d0=A[1]+B[1];U0=A[3]+B[3];V0=B[4]+ic/RI;maxf=ic;eos(A,0);eos(B,ic)
   else:ck(np.array_equal(A,A0)and np.array_equal(B,B0)and i0==ic,'chunk continuity')
   for j,(row,st) in enumerate(zip(a['flux'],a['state'])):
    dt,dd,dw,H,ds,lim,caught,lost,ic2,dn,k,res,kn,rad,af,ka,kd,area,df0,df1,rate=row;aa,bb=st;kind=(j+file['start'])%4;ck(0<=ic2<=cap+1e-18,'capacity bound');near(ic2,ic+caught-lost,1e-16,'frost ledger');ck(caught>=0 and lost>=0,'positive ice transfers');near(aa[2],A[2]-dw,2e-13,'A water');near(bb[2]+ic2,B[2]+ic+dw,2e-13,'B water');near(aa[1],A[1]-dd,1e-14,'A dry');near(bb[1],B[1]+dd,1e-14,'B dry');near(aa[3],A[3]-H,2e-5,'A energy');near(bb[3],B[3]+H,2e-5,'B energy');near(aa[13]+bb[13]-A[13]-B[13],ds,2e-8,'entropy increment');minDS=min(minDS,ds);ck(ds>=-2e-8,'entropy guard');near(aa[2]+bb[2]+ic2,W0,2e-10,'closed water');near(aa[1]+bb[1],d0,2e-13,'closed dry');near(aa[3]+bb[3],U0,3e-5,'closed energy');near(bb[4]+ic2/RI,V0,2e-12,'frost volume exclusion');eos(aa,0);eos(bb,ic2)
    if kind==2:near(H,z['K']*dt*(A[0]-B[0]),1e-9,'internal heat');near(caught+lost,0.,0.,'no frost via heat')
    elif kind==3:
     near(abs(dd)+abs(dw)+abs(H)+caught,0.,0.,'release internally isolated');sec+=dt;nsteps+=1
     fill=ic/cap if cap else 0.;r0=t['r'];r1=r0*math.sqrt(max(0.,1-fill));surf=t['count']*(2*math.pi*r1*t['L']*e['fraction']+math.pi*r0*r0*fill) if ic else 0.;near(area,surf,1e-15,'conditional exposed area');dold=df(B,eps)if ic else 0.;dnew=df(bb,eps)if ic else 0.;near(df0,dold,2e-8,'start affinity deficit');near(df1,dnew,2e-8,'end affinity deficit');ck(df1<=df0+2e-8,'affinity not worsened');ck(lost<=ic+1e-18,'release no borrowed ice')
     if alpha and dold and ic:
      rr=alpha*surf*dnew/math.sqrt(2*math.pi*RV*bb[0]);near(rate,rr,1e-12,'Hertz-Knudsen collision limit');near(res,lost-min(ic,dt*rr),1e-15,'wall implicit root replay');ck(abs(res)<=max(1e-17,2e-8*lost)+1e-18,'wall implicit root bound')
     elif fast and dold and ic:ck(ic2==0 or df1<2e-8,'full contact equilibrium')
     else:near(lost,0.,0.,'no release when inaccessible or saturated')
    else:
     aa0=max(0.,1-ic/cap) if cap else 0.;rr=t['r']*math.sqrt(aa0);ga=1/(1-e['fraction']+e['fraction']/aa0**2)if aa0 else 0.;gd=1/(1-e['fraction']+e['fraction']/aa0)if aa0 else 0.
     for v,w,label in ((af,aa0,'area fraction'),(rad,rr,'radius'),(ka,ga,'hydraulic resistance'),(kd,gd,'diff resistance')):near(v,w,1e-13,label)
     TT=(A[0]+B[0])/2;PP=(A[9]+B[9])/2;Ar=t['count']*math.pi*t['r']**2
     if kind==0:
      calc=Ar*t['r']**2*(A[9]+B[9])/(16*m.mu_co2(TT)*t['muScale']*t['L']*m.RU*TT)*ga if aa0 and t['adv'] else 0.;near(k,calc,1e-19,'pressure conductance');near(dn-dt*k*(aa[9]-bb[9]),res,dt*k*5e-10+2e-18 if dn==0 and abs(A[9]-B[9])<=5e-10 and abs(A[0]-B[0])<=1e-10 and abs(A[14]-B[14])<=2e-14 else 2e-18,'implicit residual replay');ck(abs(res)<=max(1e-17,2e-8*abs(dn))+2e-18 or (dn==0 and abs(A[9]-B[9])<=5e-10 and abs(A[0]-B[0])<=1e-10 and abs(A[14]-B[14])<=2e-14 and abs(res)<=dt*k*5e-10+2e-18),'implicit residual or exact numerical equilibrium identity');x=A[14]if A[9]>=B[9]else B[14];near(dd,dn*(1-x)*m.MD,2e-15,'pressure dry mass');near(dw,dn*x*m.MW,2e-15,'pressure water mass')
     else:
      D0=1.654e-5*(TT/273.15)**1.5*101300/PP;calc=Ar/t['L']*D0*PP/(m.RU*TT)*gd if aa0 and t['diff'] else 0.;near(k,calc,1e-19,'diff conductance');near(dn,k*(A[14]-B[14])*dt,1e-15,'diff mole flow');near(dd,-dn*m.MD,1e-15,'diff dry mass');near(dw,dn*m.MW,1e-15,'diff water mass')
     H0=dd*CP*(A[0]if dd>=0 else B[0])+dw*old.hv(A[0]if dw>=0 else B[0]);near(H,H0,2e-10,'donor enthalpy');ck(abs(dd)<=.05*(A[1]if dd>=0 else B[1])+1e-20,'dry debit');ck(abs(dw)<=.05*(A[10]if dw>=0 else B[10])+1e-20,'vapour debit')
     eqx=sat(B)/B[9];gap=max(0.,A[14]-eqx-eps*max(A[14],eqx));expected=0.
     if dw>0 and B[0]<TM-.02 and gap>0 and cap>0:
      if kind==0:
       x=eqx+eps*max(A[14],eqx);expected=max(0.,min(dw,dw-max(0.,dd)/m.MD*x/(1-x)*m.MW))
      elif A[14]>B[14]:expected=min(dw,dw*gap/(A[14]-B[14]))
     near(lim,expected,1e-18,'continuous capture affinity cap');near(caught,min(max(0.,cap-ic),e['trap']*expected),1e-17,'capture policy');near(lost,0.,0.,'no release during transport')
     if aa0:ck(kn<=.01,'continuum restriction')
     else:near(abs(dd)+abs(dw),0.,0.,'closed sleeve flux')
    gross+=caught;lostgross+=lost;maxf=max(maxf,ic2);A,B,ic=aa,bb,ic2
  near(sec,z['accepted'],1e-7,'elapsed');near(ic,z['finalFrost'],1e-16,'final frost');near(gross,z['capturedGross'],1e-15,'capture gross');near(lostgross,z['releasedGross'],1e-15,'release gross');near(maxf,z['maxFrost'],1e-16,'maximum frost');ck(nsteps==z['steps'],'step count')
 # Threshold limit as supersaturation -> 0 from either side. Both cap
 # magnitudes vanish; finite B deficit is likewise continuous in pressure.
 points=r['threshold'];last_adv=last_diff=0.
 for z in points:
  x,xe,xb=z['x'],z['xEq'],z['receiverX'];gap=max(0.,x-xe-eps*max(x,xe));a=z['advWater'];expectedA=max(0.,min(a,a-(1e-7*(1-x))*(xe+eps*max(x,xe))/(1-xe-eps*max(x,xe))*m.MW))if gap else 0.;expectedD=z['diffWater']*gap/(x-xb)if gap else 0.;near(z['advCapture'],expectedA,1e-20,'threshold adv affinity');near(z['diffCapture'],expectedD,1e-20,'threshold diff affinity');ck(z['advCapture']>=last_adv and z['diffCapture']>=last_diff,'monotone threshold limit');last_adv=z['advCapture'];last_diff=z['diffCapture']
 previous=0.
 for z in r['finiteReleaseThreshold']:
  A0=np.array([z['start'][k]for k in r['stateKeys']]);B0=np.array([z['end'][k]for k in r['stateKeys']]);ic=z['initialFrost'];ic2=z['finalFrost'];o=z['record'];eos(A0,ic);eos(B0,ic2);near(A0[2]+ic,B0[2]+ic2,1e-14,'threshold finite wall water');near(A0[3],B0[3],1e-7,'threshold finite wall energy');near(A0[4]+ic/RI,B0[4]+ic2/RI,2e-12,'threshold finite wall volume');near(ic-ic2,o['released'],1e-16,'threshold wall debit');near(B0[13]-A0[13],o['dS'],2e-8,'threshold wall entropy');ck(o['dS']>=-2e-8,'threshold wall S');near(df(A0,eps),o['deficit0'],2e-8,'threshold wall start affinity');near(df(B0,eps),o['deficit1'],2e-8,'threshold wall end affinity')
  if o['deficit0']:
   rr=o['area']*df(B0,eps)/math.sqrt(2*math.pi*RV*B0[0]);near(o['rate'],rr,1e-12,'threshold wall collision rate');near(o['released']-min(ic,rr),o['rootResidual'],1e-15,'threshold wall implicit root')
  else:near(o['released'],0.,0.,'zero affinity zero release')
  ck(o['released']+1e-20>=previous,'release amount continuous monotone control');previous=o['released']
 previous=0.
 for z in r['collisionClock']:
  A0=np.array([z['start'][k]for k in r['stateKeys']]);B0=np.array([z['end'][k]for k in r['stateKeys']]);ic=z['initialFrost'];ic2=z['finalFrost'];o=z['record'];eos(A0,ic);eos(B0,ic2);near(A0[2]+ic,B0[2]+ic2,1e-14,'collision clock water');near(A0[3],B0[3],1e-7,'collision clock energy');near(ic-ic2,o['released'],1e-16,'collision clock debit');near(B0[13]-A0[13],o['dS'],2e-8,'collision clock S');ck(o['dS']>=-2e-8,'collision clock entropy');rr=o['area']*df(B0,eps)/math.sqrt(2*math.pi*RV*B0[0]);near(o['rate'],rr,1e-12,'collision clock rate');near(o['released']-min(ic,z['dt']*rr),o['rootResidual'],1e-15,'collision clock implicit root');ck(o['released']>=previous,'collision time monotone');previous=o['released']
 ck(r['sourceQ225SHA']==sh(D/'Q-225/results.json'),'Q225 guard source hash');ck(len(r['guardControls'])==2 and all(x['failure']for x in r['guardControls']),'unsupported transport refused');ck(r['guardControls'][1]['xvap']>.25,'expanded vapor regime outside old mixture limit')
 for name in ('equilibrium-false','equilibrium-true'):
  z=runs[name];near(z['finalFrost'],z['f0'],1e-16,'no isothermal spurious frost');near(z['capturedGross']+z['releasedGross'],0.,1e-16,'no isothermal wall exchange');ck(z['accepted']==z['duration'],'equilibrium sol complete')
 for x,y in [('cold-collision','cold-collision-refined'),('warm-lag','warm-lag-refined'),('warm-collision','warm-collision-refined')]:
  a,b=runs[x],runs[y];ck(a['accepted']==b['accepted']==a['duration'],'refined horizon complete');near(a['finalFrost'],b['finalFrost'],max(1e-12,.01*b['finalFrost']),'refined frost')
 for x in ('warm-collision','warm-collision-refined','warm-fast','reopen-collision','reopen-collision-refined','reopen-fast'):near(runs[x]['finalFrost'],0.,1e-14,'uncapped accessible wall clears')
 for x in ('cold-inaccessible','warm-inaccessible','mineral-fast'):near(runs[x]['finalFrost'],0.,1e-14,'inaccessible or fast wall cleared')
 ck(runs['mineral-lag']['finalFrost']>0 and runs['mineral-collision']['finalFrost']==0,'mineral retained vs accessible contrast');near(runs['none-lag']['finalFrost'],runs['none-collision']['finalFrost'],1e-14,'none saturated policy parity')
 ck(runs['warm-lag']['finalFrost']<os['warm-next2sol']['finalFrost'],'continuous capture less than old discontinuous control');ck(runs['warm-lag']['endA']['l']==0,'warm frozen finite source')
 result=dict(passAll=True,checks=N,cases=len(runs),minStageDS=minDS,maxResiduals=dict(worst));(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',N,result)
if __name__=='__main__':main()
