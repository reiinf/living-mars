"""Independent archive ledger, EOS and implicit residual check; no step calls."""
from model import *
import json,numpy as np,hashlib
from collections import defaultdict
N=0;worst=defaultdict(float);minDS=math.inf
def ck(ok,label):
 global N;N+=1
 if not ok:raise AssertionError(label)
def near(a,b,t,label):
 e=abs(float(a)-float(b));worst[label]=max(worst[label],e);ck(e<=t,(label,a,b,e,t))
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

def main():
 global minDS
 r=json.loads((P/'results.json').read_text());source=json.loads((D/'Q-237/results.json').read_text());ck(r['sourceSHA']==sh(D/'Q-237/results.json'),'source hash');rs={z['name']:z for z in source['runs']};runs={z['name']:z for z in r['runs']}
 for name,z in runs.items():
  e=z['sleeve'];t=e['tube'];cap=RI*t['count']*math.pi*t['r']**2*t['L']*e['fraction'];near(cap,z['capacity'],1e-20,'sleeve capacity');A=B=None;ic=0.;sec=0.;gross=lostgross=0.;maxf=0.;nsteps=0;V0=W0=U0=d0=0.
  for file in z['files']:
   p=P/file['name'];ck(sh(p)==file['sha'],'archive SHA');a=np.load(p);A0,B0,i0=a['A0'],a['B0'],float(a['f0']);ck(file['end']-file['start']==len(a['flux']),'archive length')
   if A is None:
    key='end'if z['checkpoint'] in ('end','Q243-end')else 'start';s=runs[z['source']]if z['checkpoint']=='Q243-end'else rs[z['source']];k=r['stateKeys'];origA=np.array([s[key+'A'][x]for x in k]);origB=np.array([s[key+'B'][x]for x in k]);ck(np.max(np.abs(A0-origA))<1e-5,'source A checkpoint');ck(np.max(np.abs(B0-origB))<1e-5,'source B checkpoint');near(i0,s['finalFrost']if z['checkpoint']=='Q243-end'else (s['frost']if key=='end'else s['f0']),1e-18,'source frost');A,B,ic=A0,B0,i0;W0=A[2]+B[2]+ic;d0=A[1]+B[1];U0=A[3]+B[3];V0=B[4]+ic/RI;maxf=ic;eos(A,0);eos(B,ic)
   else:ck(np.array_equal(A,A0)and np.array_equal(B,B0)and i0==ic,'chunk continuity')
   for j,(row,st) in enumerate(zip(a['flux'],a['state'])):
    dt,dd,dw,H,ds,lim,caught,lost,ic2,dn,k,res,kn,rad,area,ka,kd=row;aa,bb=st;kind=(j+file['start'])%3;ck(0<=ic2<=cap+1e-18,'capacity bound');near(ic2,ic+caught-lost,1e-16,'frost ledger');ck(caught>=0 and lost>=0,'positive ice transfers');near(aa[2],A[2]-dw,2e-13,'A water');near(bb[2]+ic2,B[2]+ic+dw,2e-13,'B water');near(aa[1],A[1]-dd,1e-14,'A dry');near(bb[1],B[1]+dd,1e-14,'B dry');near(aa[3],A[3]-H,2e-5,'A energy');near(bb[3],B[3]+H,2e-5,'B energy');near(aa[13]+bb[13]-A[13]-B[13],ds,2e-8,'entropy increment');minDS=min(minDS,ds);ck(ds>=-2e-8,'entropy guard');near(aa[2]+bb[2]+ic2,W0,2e-10,'closed water');near(aa[1]+bb[1],d0,2e-13,'closed dry');near(aa[3]+bb[3],U0,3e-5,'closed energy');near(bb[4]+ic2/RI,V0,2e-12,'frost volume exclusion');eos(aa,0);eos(bb,ic2)
    if kind==2:near(H,z['K']*dt*(A[0]-B[0]),1e-9,'internal heat');near(caught,0.,0.,'no frost via heat');sec+=dt;nsteps+=1
    else:
     af=max(0.,1-ic/cap) if cap else 0.;rr=t['r']*math.sqrt(af);ga=1/(1-e['fraction']+e['fraction']/af**2)if af else 0.;gd=1/(1-e['fraction']+e['fraction']/af)if af else 0.
     for v,w,label in ((area,af,'area'),(rad,rr,'radius'),(ka,ga,'hydraulic resistance'),(kd,gd,'diff resistance')):near(v,w,1e-13,label)
     TT=(A[0]+B[0])/2;PP=(A[9]+B[9])/2;Ar=t['count']*math.pi*t['r']**2
     if kind==0:
      calc=Ar*t['r']**2*(A[9]+B[9])/(16*m.mu_co2(TT)*t['muScale']*t['L']*m.RU*TT)*ga if af and t['adv'] else 0.;near(k,calc,1e-19,'pressure conductance');near(dn-dt*k*(aa[9]-bb[9]),res,2e-18,'implicit residual replay');ck(abs(res)<=max(1e-17,2e-8*abs(dn))+2e-18,'implicit residual bound');x=A[14]if A[9]>=B[9]else B[14];near(dd,dn*(1-x)*m.MD,2e-15,'pressure dry mass');near(dw,dn*x*m.MW,2e-15,'pressure water mass');ck((A[9]-B[9])*(aa[9]-bb[9])>=0 or abs(aa[9]-bb[9])<=1e-6,'no P overshoot')
     else:
      D0=1.654e-5*(TT/273.15)**1.5*101300/PP;calc=Ar/t['L']*D0*PP/(m.RU*TT)*gd if af and t['diff'] else 0.;near(k,calc,1e-19,'diff conductance');near(dn,k*(A[14]-B[14])*dt,1e-15,'diff mole flow');near(dd,-dn*m.MD,1e-15,'diff dry mass');near(dw,dn*m.MW,1e-15,'diff water mass')
     H0=dd*CP*(A[0]if dd>=0 else B[0])+dw*old.hv(A[0]if dw>=0 else B[0]);near(H,H0,2e-10,'donor enthalpy');ck(abs(dd)<=.05*(A[1]if dd>=0 else B[1])+1e-20,'dry debit');ck(abs(dw)<=.05*(A[10]if dw>=0 else B[10])+1e-20,'vapour debit')
     peq=math.exp(old.logi(B[0])+(B[9]-m.PR)/(RI*m.RV*B[0]));expected=0.
     if dw>0 and B[0]<TM-.02 and A[14]*B[9]>peq and cap>0:
      x=peq/B[9];expected=max(0.,min(dw,dw-max(0.,dd)/m.MD*x/(1-x)*m.MW))if kind==0 else dw
     near(lim,expected,1e-18,'capture supply bound');near(caught,min(max(0.,cap-ic),e['trap']*expected),1e-17,'capture policy')
     if af:ck(kn<=.01,'continuum restriction')
     else:near(abs(dd)+abs(dw),0.,0.,'closed sleeve flux')
    if not e['fast']:near(lost,0.,0.,'lag release disabled')
    gross+=caught;lostgross+=lost;maxf=max(maxf,ic2);A,B,ic=aa,bb,ic2
  near(sec,z['accepted'],1e-7,'elapsed');near(ic,z['finalFrost'],1e-16,'final frost');near(gross,z['capturedGross'],1e-15,'capture gross');near(lostgross,z['releasedGross'],1e-15,'release gross');near(maxf,z['maxFrost'],1e-16,'maximum frost');ck(nsteps==z['steps'],'step count')
  near(z['bounds']['totalWater'],W0,1e-12,'finite stock bound input');near(z['bounds']['maxFrostFromGlobalMass'],min(cap,W0),1e-16,'strict capacity bound');ck(maxf<=min(cap,W0)+1e-16,'frost within finite bound')
 # Validate convergence/specific controls without asserting physical field rates.
 near(runs['overlap']['finalFrost'],rs['full-refined']['frost'],2e-12,'short Q237 explicit overlap');a,b=runs['opening-1sol'],runs['opening-1sol-refined'];ck(a['accepted']==b['accepted']==r['solSeconds'],'cold sol complete');ck(abs(a['finalFrost']-b['finalFrost'])<.01*b['finalFrost'],'cold refinement');near(runs['sealed-1sol']['netWater'],0.,1e-14,'sealed long water');near(runs['sealed-1sol']['netDry'],0.,1e-14,'sealed long dry')
 # Long warm controls, full freezing, and finite full-contact energy bound.
 for x,y in [('warm-3sol','warm-3sol-refined'),('warm-next2sol','warm-next2sol-refined')]:
  a,b=runs[x],runs[y];ck(a['accepted']==b['accepted']==a['duration'],'warm horizon complete');ck(abs(a['finalFrost']-b['finalFrost'])<.001*b['finalFrost'],'warm refinement')
 a,b=runs['warm-next2sol'],runs['warm-next2sol-refined'];ck(a['endA']['l']==b['endA']['l']==0 and abs(a['firstAllFrozen']-b['firstAllFrozen'])<=900.,'warm all-frozen convergence');near(runs['warm-fast-3sol']['finalFrost'],0.,0.,'warm full chemical contact no frost');near(runs['warm-fast-next2sol']['finalFrost'],0.,0.,'warm full chemical contact remains clear')
 bounds=json.loads((P/'bounds.json').read_text());ck(bounds['sourceSHA']==sh(P/'results.json'),'bound source hash')
 for b in bounds['cases']:
  z=runs[b['name']];A,B,ice=z['endA'],z['endB'],z['finalFrost'];d=A['d']+B['d'];w=A['w']+B['w']+ice;U=A['U']+B['U'];V=A['V']+B['V']+ice/RI;C=A['C']+B['C'];g=b['globalStock'];eq=b['fullyMixedFiniteEquilibrium'];on=b['firstGlobalMeltState'];wall=b['wallFullContactEquilibrium']
  for key,val in [('dry',d),('water',w),('U',U),('V',V),('C',C)]:near(g[key],val,1e-10,'global bound stock')
  for s in (eq,on,wall):eos([s[k]for k in r['stateKeys']],0.)
  for s in (eq,on):
   near(s['w'],w,1e-12,'global equilibrium water');near(s['V'],V,2e-12,'global equilibrium volume');near(s['d'],d,1e-14,'global equilibrium dry');near(s['C'],C,1e-10,'global capacity')
  near(eq['U'],U,3e-5,'global equilibrium U');ck(eq['S']>=A['S']+B['S']-1e-8,'global equilibrium S');near(on['U']-U,b['energyToFirstGlobalMelt'],1e-6,'finite energy to melt');near(on['l'],0.,1e-12,'first melt no liquid');near(m.RV*on['T']*(old.logl(on['T'])+old.SHIFT-old.logi(on['T']))+(on['P']-m.PR)*(1/q.old.RL-1/RI),0.,1e-5,'first melt chemical equality');ck(U<on['U'] and eq['l']==0,'no global equilibrium liquid')
  near(wall['U'],B['U'],3e-5,'wall full contact U');near(wall['w'],B['w']+ice,1e-12,'wall full contact stock');near(wall['V'],B['V']+ice/RI,2e-12,'wall full contact volume');near(ice-min(ice,wall['i']),b['frostMustReleaseForFullWallContact'],1e-16,'wall required release');ck(wall['S']>=B['S']-1e-8,'wall equilibrium entropy');near(b['strictSleeveMassUpper'],min(w,z['capacity']),1e-16,'arbitrary-transient wall capacity bound')
 result=dict(passAll=True,checks=N,cases=len(runs),minStageDS=minDS,maxResiduals=dict(worst));(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',N,result)
if __name__=='__main__':main()
