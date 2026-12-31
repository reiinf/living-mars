"""Independent finite-energy and entropy checks on every new step."""
import json,math,numpy as np,hashlib
from pathlib import Path
from scipy.integrate import quad
import model as x
D=x.D;P=x.P;q=x.q
j=json.load(open(P/'results.json'));n=0;worstU=0.;worstS=0.;worstF=0.;minStepS=1e30;worstBalance=0.
def ck(v):
 global n
 assert v
 n+=1
# independent dry above-310 integration, use constant below Q202 cutoff.
def dry(T):
 def cp(t):
  z=t/1000;return 140.8749+47.15201*z-12.22770*z*z+1.721771*z*z*z-3.147210/(z*z)
 return (T,math.log(T/q.TM))if T<=310 else(310+quad(lambda t:cp(t)/cp(310),310,T,epsabs=1e-10)[0],math.log(310/q.TM)+quad(lambda t:cp(t)/(cp(310)*t),310,T,epsabs=1e-12)[0])
for r in j['runs']:
 f=P/r['archive'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==r['sha']);z=np.load(f);U=z['U0'];T=z['T0'];S=z['S0'];U0=U.copy();S0=S.copy();N=len(U);ee=r['edges'];a=r['source']['pore'];b=r['source']['receiver'];C=r['source']['soilC']+r['source']['sourceC'];nd=len(r['source']['soilC'])
 for row in z['rows']:
  t,dt,la,lb,va,vb=row[:6];un,tn,sn=row[6:6+N],row[6+N:6+2*N],row[6+2*N:6+3*N];flux=row[6+3*N:]
  expected=np.asarray([dt*k*(T[int(right)]-T[int(left)])for left,right,k in ee]);er=max(abs(expected-flux),default=0.);worstF=max(worstF,er);ck(er<1e-9)
  delta=np.zeros(N)
  for (left,right,k),h in zip(ee,expected):delta[int(left)]+=h;delta[int(right)]-=h
  er=max(abs(un-U-delta));worstBalance=max(worstBalance,er);ck(er<3e-7);ck(abs(sum(un)-sum(U0))<1e-5)
  for A,v,l,ti,ui,si in zip((a,b),(va,vb),(la,lb),tn[:2],un[:2],sn[:2]):
   d,w,V,Cp=[A.get(k,0.)for k in ('d','w','V','C')];i=w-v-l;G=V-i*q.VI-l*q.VL;pd=d*q.R*ti/G;pv=v*q.RV*ti/G;pp=pd+pv
   uu=d*q.CV*ti+v*(q.old.hv(ti)-q.RV*ti)+i*(q.old.hc(ti,'ice')-q.PR*q.VI)+l*(q.old.hc(ti,'liquid')-q.PR*q.VL)+Cp*ti
   es=d*q.s_d(ti,pd)+(v*q.s_v(ti,pv)if v else 0)+i*q.s_c(ti,'ice')+l*q.s_c(ti,'liquid')+Cp*math.log(ti/q.TM)
   worstU=max(worstU,abs(ui-uu));worstS=max(worstS,abs(si-es));ck(abs(ui-uu)<1e-4);ck(abs(si-es)<1e-7)
   ck(i>=-1e-13 and l>=0 and v>=0 and G>0 and pp<=50000 and q.LO<=ti<=q.HI)
   if i>1e-12:
    ck(abs(q.RV*ti*(math.log(pv)-q.log_sat(ti,'ice'))-(pp-q.PR)*q.VI)<1e-5)
   if l>1e-12:
    ck(abs(q.RV*ti*(math.log(pv)-q.log_sat(ti,'liquid'))-(pp-q.PR)*q.VL)<1e-5)
  for k,(ti,ui,si,ci)in enumerate(zip(tn[2:],un[2:],sn[2:],C)):
   hh,ss=dry(float(ti))if k<nd else(float(ti),math.log(ti/q.TM))
   ck(abs(ui-ci*hh)<1e-4);ck(abs(si-ci*ss)<1e-7)
  ds=sum(sn-S);minStepS=min(minStepS,ds);ck(ds>=-1e-7)
  ck(min(tn)>=min(T)-1e-8 and max(tn)<=max(T)+1e-8)
  U,T,S=un,tn,sn
 ck(abs(sum(S-S0)-r['totalEntropyGain'])<1e-8)
 # independently try one final terminal projection (no prior model changes).
 for i,A in enumerate((a,b)):
  d,w,V,Cp=[A.get(k,0.)for k in ('d','w','V','C')]
  # direct Q225 rigid finite substrate decoder
  st=x.x.g.q225.rigid(d,w,Cp,V,U[i]);ck(abs(st['T']-T[i])<1e-7)
  ck(abs(st['l']-r['closingA'if i==0 else 'closingB']['l'])<1e-7)
# Exact old Q231 warm pair arithmetic comparison, including phase disappearance.
prior=json.load(open(D/'Q-231/results.json'));p=prior['warm']['thermal'];old=np.load(D/'Q-231'/p['archive'])
r=next(a for a in j['runs']if a['name']=='warm-pair-prior');ar=np.load(P/r['archive'])['rows'];errT=float(max(np.max(abs(old['A'][:,0]-ar[:,8])),np.max(abs(old['B'][:,0]-ar[:,9]))))
errL=float(np.max(abs(old['A'][:,12]-ar[:,2])));ck(errT<2e-6);ck(errL<1e-6);ck(r['firstFreeze']==p['firstAllFrozen']['t'])
# Q243 cold pair verification: real coupled archive also contains tiny gas packets,
# so compare finite thermal relaxation, not bitwise EOS identity.
q243=json.load(open(D/'Q-243/results.json'));pair=[]
for name,source in [('q214-opening-pair','opening-1sol'),('q208-mineral-pair','mineral-1sol'),('q208-none-pair','none-1sol')]:
 r=next(a for a in j['runs']if a['name']==name);o=next(a for a in q243['runs']if a['name']==source)
 delta=[r['closingA']['T']-o['endA']['T'],r['closingB']['T']-o['endB']['T']]
 pair.append(dict(name=name,deltaT=delta));ck(max(abs(v)for v in delta)<.003)
out=dict(checks=n,maxU=worstU,maxS=worstS,maxFlux=worstF,maxStepBalance=worstBalance,minEntropy=minStepS,warmPriorMaxT=errT,warmPriorMaxLiquid=errL,coldPairQ243=pair)
json.dump(out,open(P/'verification.json','w'),indent=2);print(out)
