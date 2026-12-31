"""Independent arithmetic replay, including a separate series root bisection."""
from model import *
import json,numpy as np,hashlib
from collections import defaultdict
N=0;worst=defaultdict(float);minDS=math.inf;minInterfaceRate=math.inf;minFilmRate=math.inf;maxInterfaceRate=0.;maxFilmRate=0.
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
def df(B):
 p=sat(B);return max(0.,p-B[8]-EPS*max(p,B[8]))
def geom(e,ice):
 t=e['sleeve']['tube'];L=t['L']*e['sleeve']['fraction'];N=t['count'];r0=t['r'];capacity=RI*N*math.pi*r0*r0*L;r=r0*math.sqrt(max(0.,1-ice/capacity))if capacity else 0.;side=2*math.pi*r*L*N;face=math.pi*(r0*r0-r*r)*N;cross=math.pi*r*r*N;result=[]
 if e['geometry']=='nofilm':return [(side+face,side+face,0.,r0)]if side+face else []
 if side>0:result.append((side,side,r0,r0)if e['geometry']=='radial'else(side,cross,L,r))
 if face>0:result.append((face,face,r0,r0))
 return result

def ref_series(e,ice,B,xbulk,deposit,stored=None):
 global minInterfaceRate,minFilmRate,maxInterfaceRate,maxFilmRate
 T,P0=B[0],B[9];xe=sat(B)/P0;alpha=e['alphaCapture']if deposit else e['alphaRelease'];sign=1 if deposit else -1;gap=max(0.,sign*(xbulk-xe)-EPS*max(xbulk,xe));xeff=xe+sign*gap;D=(1.654e-5*101300 if e['binary']=='wallace'else 1.387e-5*100000)*(T/273.15)**1.5/P0;g=geom(e,ice)if gap and alpha else [];total=0.
 # Machine roundoff in r0²-r² can leave a zero area numerator ~1e-23;
 # use actual coverage computed from mass to reconstruct exact face.
 t=e['sleeve']['tube'];cap=RI*t['count']*math.pi*t['r']**2*t['L']*e['sleeve']['fraction'];af=max(0.,1-ice/cap)if cap else 0.;r=t['r']*math.sqrt(af);side=t['count']*2*math.pi*r*t['L']*e['sleeve']['fraction'];face=t['count']*math.pi*t['r']**2*(1-af);cross=t['count']*math.pi*r*r
 g=[]
 if gap and alpha:
  if e['geometry']=='nofilm':
   if side+face:g=[(side+face,side+face,0.,t['r'])]
  else:
   if side:g.append((side,side,t['r'],t['r'])if e['geometry']=='radial'else(side,cross,t['L']*e['sleeve']['fraction'],r))
   if face:g.append((face,face,t['r'],t['r']))
 if stored is not None:ck(sum(row[0]>0 for row in stored)==len(g),'series path count')
 for idx,(Ai,Ag,L,r) in enumerate(g):
  K=alpha*Ai*P0/math.sqrt(2*math.pi*RV*T);Dk=(2/3)*r*math.sqrt(8*RV*T/math.pi);beta=D/Dk if e['kn']else 0.;G=Ag/L*D*P0/(m.RU*T)*m.MW if L else 0.
  def gn(eta):
   high=xeff if deposit else xe-eta*gap
   return G*math.log1p((1-eta)*gap/(1-high+beta))/gap
  if L:
   left,right=0.,1.
   for _ in range(60):
    mid=(left+right)/2
    if K*mid>gn(mid):right=mid
    else:left=mid
   eta=(left+right)/2;rate=K*eta*gap;fg=gn(eta)*gap;alphaEq=(G/(1-xe+beta))/(Ai*P0/math.sqrt(2*math.pi*RV*T))
  else:eta=1.;rate=K*gap;fg=rate;alphaEq=-1.
  total+=rate
  # Separate entropy production of the isothermal constitutive paths.
  # This is not added to the already balanced finite-bank entropy.
  xs=xe+sign*eta*gap;si=RV*rate*math.log(xs/xe if deposit else xe/xs);sg=RV*rate*math.log(xeff/xs if deposit else xs/xeff);st=RV*rate*math.log(xeff/xe if deposit else xe/xeff)
  ck(si>=-1e-18 and sg>=-1e-18,'separate film and interface entropy production');near(si+sg,st,max(1e-18,2e-8*abs(st)),'chemical affinity entropy partition');minInterfaceRate=min(minInterfaceRate,si);minFilmRate=min(minFilmRate,sg);maxInterfaceRate=max(maxInterfaceRate,si);maxFilmRate=max(maxFilmRate,sg)
  if stored is not None:
   row=stored[idx];vals=[Ai,Ag,L,r,D,Dk,beta,eta,K,G,xe,xbulk,xeff,gap,rate,fg,alphaEq]
   for v,w,key in zip(row,vals,('Ai','Ag','L','radius','D12','Dk','beta','eta','HK','film G','xeq','xbulk','xeff','gap','rate','filmRate','alphaEqual')):near(v,w,max(2e-13 if key=='eta'else 1e-18,2e-8*abs(w)),f'series {key}')
   ck(0<=row[7]<=1,'interface x in interval');near(row[14],row[15],max(1e-18,2e-8*row[14]),'series flux match');ck(row[14]<=K*gap+1e-18,'series below no-film HK')
 return total

def main():
 global minDS
 r=json.loads((P/'results.json').read_text());q249=json.loads((D/'Q-249/results.json').read_text());ck(r['sourceQ249SHA']==sh(D/'Q-249/results.json')and r['sourceQ225SHA']==sh(D/'Q-225/results.json'),'source hashes');rs={z['name']:z for z in q249['runs']};runs={z['name']:z for z in r['runs']};pk=r['pathKeys']
 for name,z in runs.items():
  policy=z['policy'];e=policy['sleeve'];t=e['tube'];cap=RI*t['count']*math.pi*t['r']**2*t['L']*e['fraction'];near(cap,z['capacity'],1e-20,'sleeve capacity');A=B=None;ic=0.;sec=0.;gross=lostgross=0.;maxf=0.;nsteps=0;V0=W0=U0=d0=0.;ca=0.;ra=0.
  for file in z['files']:
   p=P/file['name'];ck(sh(p)==file['sha'],'archive SHA');a=np.load(p);A0,B0,i0=a['A0'],a['B0'],float(a['f0']);ck(file['end']-file['start']==len(a['flux']),'archive length')
   if A is None:
    s=rs[z['source']];k=r['stateKeys'];origA=np.array([s['startA'][x]for x in k]);origB=np.array([s['startB'][x]for x in k]);ck(np.max(np.abs(A0-origA))<1e-5,'source A checkpoint');ck(np.max(np.abs(B0-origB))<1e-5,'source B checkpoint');near(i0,s['f0'],1e-18,'source frost');A,B,ic=A0,B0,i0;W0=A[2]+B[2]+ic;d0=A[1]+B[1];U0=A[3]+B[3];V0=B[4]+ic/RI;maxf=ic;eos(A,0);eos(B,ic)
   else:ck(np.array_equal(A,A0)and np.array_equal(B,B0)and i0==ic,'chunk continuity')
   for j0,(row,st,film) in enumerate(zip(a['flux'],a['state'],a['film'])):
    dt,dd,dw,H,ds,lim,caught,lost,ic2,dn,k,res,kn,rad,af,ka,kd,rate,budget,df0,df1,startRate=row;aa,bb=st;kind=(j0+file['start'])%4;ck(0<=ic2<=cap+1e-18,'capacity bound');near(ic2,ic+caught-lost,1e-16,'frost ledger');ck(caught>=0 and lost>=0,'positive ice transfers');near(aa[2],A[2]-dw,2e-13,'A water');near(bb[2]+ic2,B[2]+ic+dw,2e-13,'B water');near(aa[1],A[1]-dd,1e-14,'A dry');near(bb[1],B[1]+dd,1e-14,'B dry');near(aa[3],A[3]-H,2e-5,'A energy');near(bb[3],B[3]+H,2e-5,'B energy');near(aa[13]+bb[13]-A[13]-B[13],ds,2e-8,'entropy increment');minDS=min(minDS,ds);ck(ds>=-2e-8,'entropy guard');near(aa[2]+bb[2]+ic2,W0,2e-10,'closed water');near(aa[1]+bb[1],d0,2e-13,'closed dry');near(aa[3]+bb[3],U0,3e-5,'closed energy');near(bb[4]+ic2/RI,V0,2e-12,'frost volume exclusion');eos(aa,0);eos(bb,ic2)
    if kind==2:near(H,z['K']*dt*(A[0]-B[0]),1e-9,'internal heat');near(caught+lost+rate+budget,0.,0.,'no frost via heat')
    elif kind==3:
     near(abs(dd)+abs(dw)+abs(H)+caught,0.,0.,'release internally isolated');sec+=dt;nsteps+=1
     d0v=df(B)if ic else 0.;d1v=df(bb)if ic else 0.;near(df0,d0v,2e-8,'start affinity deficit');near(df1,d1v,2e-8,'end affinity deficit');ck(df1<=df0+2e-8,'affinity not worsened');ck(lost<=ic+1e-18,'release no borrowed ice')
     rr0=ref_series(policy,ic,B,B[14],False)if ic else 0.;near(startRate,rr0,max(1e-18,2e-8*rr0),'start release series rate')
     rr=ref_series(policy,ic,bb,bb[14],False,film)if ic and rr0 else 0.;near(rate,rr,max(1e-18,2e-8*rr),'end release series rate');near(res,lost-min(ic,dt*rate),1e-15,'wall implicit root replay');ck(abs(res)<=max(1e-17,2e-8*lost)+1e-18,'wall implicit root bound')
    else:
     aa0=max(0.,1-ic/cap) if cap else 0.;rr=t['r']*math.sqrt(aa0);ga=1/(1-e['fraction']+e['fraction']/aa0**2)if aa0 else 0.;gd=1/(1-e['fraction']+e['fraction']/aa0)if aa0 else 0.
     for v,w,label in ((af,aa0,'area fraction'),(rad,rr,'radius'),(ka,ga,'hydraulic resistance'),(kd,gd,'diff resistance')):near(v,w,1e-13,label)
     TT=(A[0]+B[0])/2;PP=(A[9]+B[9])/2;Ar=t['count']*math.pi*t['r']**2
     if kind==0:
      calc=Ar*t['r']**2*(A[9]+B[9])/(16*m.mu_co2(TT)*t['muScale']*t['L']*m.RU*TT)*ga if aa0 and t['adv'] else 0.;near(k,calc,1e-19,'pressure conductance');ident=dn==0 and abs(A[9]-B[9])<=5e-10 and abs(A[0]-B[0])<=1e-10 and abs(A[14]-B[14])<=2e-14;near(dn-dt*k*(aa[9]-bb[9]),res,dt*k*5e-10+2e-18 if ident else 2e-18,'implicit residual replay');ck(abs(res)<=max(1e-17,2e-8*abs(dn))+2e-18 or ident and abs(res)<=dt*k*5e-10+2e-18,'implicit root bound');x=A[14]if A[9]>=B[9]else B[14];near(dd,dn*(1-x)*m.MD,2e-15,'pressure dry mass');near(dw,dn*x*m.MW,2e-15,'pressure water mass')
     else:
      D0=1.654e-5*(TT/273.15)**1.5*101300/PP;calc=Ar/t['L']*D0*PP/(m.RU*TT)*gd if aa0 and t['diff'] else 0.;near(k,calc,1e-19,'diff conductance');near(dn,k*(A[14]-B[14])*dt,1e-15,'diff mole flow');near(dd,-dn*m.MD,1e-15,'diff dry mass');near(dw,dn*m.MW,1e-15,'diff water mass')
     H0=dd*CP*(A[0]if dd>=0 else B[0])+dw*old.hv(A[0]if dw>=0 else B[0]);near(H,H0,2e-10,'donor enthalpy');ck(abs(dd)<=.05*(A[1]if dd>=0 else B[1])+1e-20,'dry debit');ck(abs(dw)<=.05*(A[10]if dw>=0 else B[10])+1e-20,'vapour debit')
     eqx=sat(B)/B[9];gap=max(0.,A[14]-eqx-EPS*max(A[14],eqx));expected=0.
     if dw>0 and B[0]<TM-.02 and gap>0 and cap>0:
      if kind==0:
       x=eqx+EPS*max(A[14],eqx);expected=max(0.,min(dw,dw-max(0.,dd)/m.MD*x/(1-x)*m.MW))
      elif A[14]>B[14]:expected=min(dw,dw*gap/(A[14]-B[14]))
     near(lim,expected,1e-18,'continuous capture affinity cap');rrate=ref_series(policy,ic,B,A[14],True,film)if B[0]<TM-.02 and A[14]>eqx and ic<cap else 0.;near(rate,rrate,max(1e-18,2e-8*rrate),'capture series rate');exbudget=dt*rate if kind==0 else max(0.,dt*rate-ca);near(budget,exbudget,1e-18,'shared film budget');near(caught,min(max(0.,cap-ic),e['trap']*expected,budget),1e-17,'capture policy');near(lost,0.,0.,'no release during transport')
     if kind==0:ca=caught;ra=rate
     else:ck(ca+caught<=dt*max(ra,rate)+1e-17,'combined film capture budget')
     if aa0:ck(kn<=.01,'continuum restriction')
     else:near(abs(dd)+abs(dw),0.,0.,'closed sleeve flux')
    gross+=caught;lostgross+=lost;maxf=max(maxf,ic2);A,B,ic=aa,bb,ic2
  near(sec,z['accepted'],1e-7,'elapsed');near(ic,z['finalFrost'],1e-16,'final frost');near(gross,z['capturedGross'],1e-15,'capture gross');near(lostgross,z['releasedGross'],1e-15,'release gross');near(maxf,z['maxFrost'],1e-16,'maximum frost');ck(nsteps==z['steps'],'step count')
 # Static rate and finite isolated release controls are evaluated against
 # the same independently solved film/interface equations and ledgers.
 def stored(arr):
  x=np.zeros((2,len(pk)));assert len(arr)<=2
  for ii,row in enumerate(arr):x[ii]=[row[k]if row[k]is not None else -1. for k in pk]
  return x
 for z in r['staticSeries']:
  B=np.array([z['B'][k] for k in r['stateKeys']]);rr=ref_series(z['policy'],z['frost'],B,B[14],False,stored(z['paths']));near(z['rate'],rr,max(1e-18,2e-8*rr),'static series rate');near(z['inventoryOverInitialRate'],z['frost']/z['rate'],1e-8,'inventory/rate diagnostic')
  for x,y in zip(z['paths'],z['quasiSteadyScreen']):
   vol=x['Ag']*x['L'];De=x['D12']/(1+x['beta']);near(y['filmVolume'],vol,1e-18,'film volume screen');near(y['diluteEffectiveD'],De,1e-18,'film effective D screen');near(y['diffusiveRelaxationSeconds'],x['L']**2/De if x['L']else 0.,1e-12,'film timescale screen');near(y['conditionalGasWaterCapacity'],vol*z['B']['P']*max(x['xbulk'],x['xeq'])/(RV*z['B']['T']),1e-18,'film vapor capacity screen');xs=x['xeq']-x['eta']*x['gap'];near(y['interfaceChemicalEntropyRate'],RV*x['rate']*math.log(x['xeq']/xs),1e-18,'static interface chemical entropy');near(y['filmChemicalEntropyRate'],RV*x['rate']*math.log(xs/x['xeff']),1e-18,'static film chemical entropy')
 for z in r['finiteRelease']:
  A0=np.array([z['start'][k]for k in r['stateKeys']]);B0=np.array([z['end'][k]for k in r['stateKeys']]);ic=z['initialFrost'];ic2=z['finalFrost'];o=z['record'];eos(A0,ic);eos(B0,ic2);near(A0[2]+ic,B0[2]+ic2,1e-14,'finite wall water');near(A0[3],B0[3],1e-7,'finite wall energy');near(A0[4]+ic/RI,B0[4]+ic2/RI,2e-12,'finite wall volume');near(ic-ic2,o['released'],1e-16,'finite wall debit');near(B0[13]-A0[13],o['dS'],2e-8,'finite wall entropy');ck(o['dS']>=-2e-8,'finite wall S');rr=ref_series(z['policy'],ic,B0,B0[14],False,stored(o['paths']));near(o['rate'],rr,max(1e-18,2e-8*rr),'finite wall series');near(o['released']-min(ic,z['dt']*o['rate']),o['rootResidual'],1e-15,'finite wall implicit root')
 for z in r['residence']:
  run=runs[z['name']];prev=peak=run['f0'];integ=duration=0.;npositive=0
  for ff in run['files']:
   ar=np.load(P/ff['name'])['flux']
   for kk,row in enumerate(ar):
    if (ff['start']+kk)%4!=3:continue
    dt,ice=row[0],row[8];peak=max(peak,ice);integ+=(prev+ice)*.5*dt;duration+=dt if ice>0 else 0.;npositive+=int(ice>0);prev=ice
  near(z['peakAfterWall'],peak,1e-16,'residence peak');near(z['trapezoidIceTime'],integ,1e-12,'residence integral');near(z['secondsWithPositiveEndIce'],duration,1e-8,'residence duration');ck(z['positiveEndSteps']==npositive,'residence step count')
 ck(len(r['guardControls'])==2 and all(x['failure']for x in r['guardControls']),'unsupported transport refused')
 for name in ('eq-empty','eq-seeded'):
  z=runs[name];near(z['finalFrost'],z['f0'],1e-16,'no isothermal spurious frost');near(z['capturedGross']+z['releasedGross'],0.,1e-16,'no isothermal exchange');ck(z['accepted']==z['duration'],'equilibrium sol complete')
 for x,y in [('cold-axial','cold-axial-refined'),('warm-axial','warm-axial-refined'),('reopen-radial','reopen-radial-refined'),('reopen-axial','reopen-axial-refined'),('reopen-axial-1sol','reopen-axial-1sol-refined')]:
  a,b=runs[x],runs[y];ck(a['accepted']==b['accepted']==a['duration'],'refined horizon complete');near(a['finalFrost'],b['finalFrost'],max(1e-9,.05*max(a['finalFrost'],b['finalFrost'])),'refined frost')
 # Stronger relative convergence and conditional residence comparisons.
 a,b=runs['cold-axial'],runs['cold-axial-refined'];ck(abs(a['finalFrost']-b['finalFrost'])<.01*b['finalFrost'],'cold axial relative convergence')
 a,b=runs['warm-axial'],runs['warm-axial-refined'];ck(abs(a['capturedGross']-b['capturedGross'])<.01*b['capturedGross'],'warm axial gross convergence');ck(a['finalFrost']==b['finalFrost']==0,'warm accessible eventually clear')
 residence={x['name']:x for x in r['residence']};a,b=residence['warm-axial'],residence['warm-axial-refined'];ck(abs(a['trapezoidIceTime']-b['trapezoidIceTime'])<.05*b['trapezoidIceTime'],'warm axial retained-time convergence');ck(a['peakAfterWall']>residence['warm-radial']['peakAfterWall'],'film changes actual macro retention')
 a,b=runs['reopen-axial'],runs['reopen-axial-refined'];ck(abs(a['finalFrost']-b['finalFrost'])<.01*b['finalFrost'] and a['finalFrost']>0,'short axial reopening convergence');a,b=runs['reopen-axial-1sol'],runs['reopen-axial-1sol-refined'];ck(a['finalFrost']==b['finalFrost']==0 and abs(a['firstClearAfterFrost']-b['firstClearAfterFrost'])<=600.,'long axial clear convergence');a,b=runs['reopen-radial'],runs['reopen-radial-refined'];ck(a['finalFrost']==b['finalFrost']==0 and abs(a['firstClearAfterFrost']-b['firstClearAfterFrost'])<=10.,'radial first clear convergence')
 result=dict(passAll=True,checks=N,cases=len(runs),minStageDS=minDS,chemicalEntropyRates=dict(minInterface=minInterfaceRate,minFilm=minFilmRate,maxInterface=maxInterfaceRate,maxFilm=maxFilmRate),maxResiduals=dict(worst));(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',N,result)
if __name__=='__main__':main()
