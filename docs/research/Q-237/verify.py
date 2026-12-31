"""Independent arithmetic replay of archives; no integration calls."""
from model import *
import json,numpy as np,hashlib
from collections import defaultdict
N=0;worst=defaultdict(float)
def ck(ok,label):
 global N;N+=1
 if not ok:raise AssertionError(label)
def near(a,b,t,label):
 e=abs(float(a)-float(b));worst[label]=max(worst[label],e);ck(e<=t,(label,a,b,e,t))
def sh(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def eos(s,f):
 T,d,w,U,V,C,Vg,pd,pv,pp,v,i,l,S,x=map(float,s);ck(min(d,w,V,Vg,pd,v,i,l,f)>=0,'nonnegative');near(v+i+l,w,2e-13,'phase mass');near(V-Vg,i/RI+l/q.old.RL,2e-12,'bulk volume');near(pd,d*R*T/Vg,2e-7,'dry gas EOS');near(pv,v*RV*T/Vg,2e-8,'vapor EOS');near(pp,pd+pv,5e-8,'pressure');near(x,pv/pp,1e-12,'mole fraction')
 u=C*T+d*(CP-R)*T+v*(old.hv(T)-RV*T)+(i+f)*(old.hc(T,'ice')-PR/RI)+l*(old.hc(T,'liquid')-PR/q.old.RL)
 def sv(p):return m.CPV*math.log(T/TM)-RV*math.log(p/PR)
 def sc(kind):
  log=old.logi(T) if kind=='ice' else old.logl(T)+old.SHIFT
  return m.CPV*math.log(T/TM)-RV*(log-math.log(PR))-(old.hv(T)-old.hc(T,kind))/T
 ent=C*math.log(T/TM)+d*(CP*math.log(T/TM)-R*math.log(pd/PR))+(v*sv(pv) if v else 0)+(i+f)*sc('ice')+l*sc('liquid');near(U,u,2e-5,'EOS U');near(S,ent,2e-8,'EOS S')
 if i>0:
  near(math.log(pv)-old.logi(T)-(pp-PR)/(RI*RV*T),0.,1e-8,'bulk ice saturation')
 if l>0:
  near(math.log(pv)-old.logl(T)-old.SHIFT-(pp-PR)/(q.old.RL*RV*T),0.,1e-8,'bulk liquid saturation')
 if f:ck(T<TM-.02,'frost finite cold anchor')

def main():
 r=json.loads((P/'results.json').read_text());ck(r['sourceSHA']==sh(D/'Q-231/results.json'),'source archive');results={z['name']:z for z in r['runs']};base=json.loads((D/'Q-231/results.json').read_text());oldruns={z['case']:z for z in base['runs']};skey=r['stateKeys'];fkey=r['fluxKeys'];si={k:i for i,k in enumerate(skey)};fi={k:i for i,k in enumerate(fkey)}
 for name,z in results.items():
  p=P/z['archive'];ck(sh(p)==z['sha'],'archive hash');n=np.load(p);A,B=n['A0'],n['B0'];f=float(n['f0']);e=z['sleeve'];t=e['tube'];cap=RI*t['count']*math.pi*t['r']**2*t['L']*e['fraction'];near(cap,z['capacity'],1e-20,'capacity');eos(A,0);eos(B,f);tot=A[2]+B[2]+f;dry=A[1]+B[1];U=A[3]+B[3];V0=B[4]+f/RI;endsec=0.
  for j,(row,st) in enumerate(zip(n['flux'],n['state'])):
   dt,dd,dw,H,ds,lim,caught,lost,f2,dn,kn,rad,area,ka,kd=row;aa,bb=st;kind=j%3
   ck(0<=f2<=cap+1e-20,'bounded frost');near(f2,f+caught-lost,1e-16,'frost ledger');ck(caught>=0 and lost>=0,'phase transfers positive');ck(caught<=lim*e['trap']+1e-18,'capture supply bound');near(aa[2],A[2]-dw,2e-13,'water from A');near(bb[2]+f2,B[2]+f+dw,2e-13,'water to B');near(aa[1],A[1]-dd,1e-14,'dry from A');near(bb[1],B[1]+dd,1e-14,'dry to B');near(aa[3],A[3]-H,2e-5,'A energy transfer');near(bb[3],B[3]+H,2e-5,'B energy transfer');near(aa[13]+bb[13]-A[13]-B[13],ds,2e-8,'entropy ledger');ck(ds>=-2e-8,'finite entropy guard');near(aa[2]+bb[2]+f2,tot,1e-11,'closed water');near(aa[1]+bb[1],dry,1e-13,'closed dry');near(aa[3]+bb[3],U,2e-5,'closed U');near(bb[4]+f2/RI,V0,2e-12,'wall displaced volume');eos(aa,0);eos(bb,f2)
   if kind==2:near(H,z['K']*dt*(A[0]-B[0]),1e-9,'internal conduction');near(caught,0.,0.,'no frost via heat');endsec+=dt
   else:
    af=max(0.,1-f/cap) if cap else 0.;rr=t['r']*math.sqrt(af);ga=1/(1-e['fraction']+e['fraction']/af**2)if af else 0.;gd=1/(1-e['fraction']+e['fraction']/af)if af else 0.
    for v,w,k in [(area,af,'area'),(rad,rr,'radius'),(ka,ga,'adv resistance'),(kd,gd,'diff resistance')]:near(v,w,1e-13,k)
    if af:
     TT=(A[0]+B[0])/2;PP=(A[9]+B[9])/2;mu=m.mu_co2(TT)*t['muScale'];Ar=t['count']*math.pi*t['r']**2
     if kind==0:
      flow=Ar*t['r']**2*(A[9]**2-B[9]**2)/(16*mu*t['L']*m.RU*TT)*ga*dt if t['adv'] else 0.;x=A[14] if flow>=0 else B[14];near(dd,flow*(1-x)*m.MD,2e-14,'adv dry');near(dw,flow*x*m.MW,2e-14,'adv vapor')
     else:
      diff=1.654e-5*(TT/273.15)**1.5*101300/PP;flow=Ar/t['L']*diff*PP/(m.RU*TT)*(A[14]-B[14])*gd*dt if t['diff'] else 0.;near(dd,-flow*m.MD,2e-14,'diff dry');near(dw,flow*m.MW,2e-14,'diff vapor')
     near(dn,flow,2e-12,'molar flow');ck(kn<=.01,'Kn')
    else:near(abs(dd)+abs(dw),0.,0.,'ideal closed sleeve')
    dh=dd*CP*(A[0] if dd>=0 else B[0])+dw*old.hv(A[0]if dw>=0 else B[0]);near(H,dh,2e-10,'donor enthalpy')
    p_eq=math.exp(old.logi(B[0])+(B[9]-PR)/(RI*RV*B[0]));upx=A[14];expected=0.
    if dw>0 and B[0]<TM-.02 and upx*B[9]>p_eq and cap>0:
     x=p_eq/B[9];expected=max(0.,min(dw,dw-max(0.,dd)/m.MD*x/(1-x)*m.MW)) if kind==0 else dw
    near(lim,expected,1e-18,'supersaturation supply cap');near(caught,min(max(0.,cap-f),e['trap']*expected),1e-17,'capture policy')
   if not e['fast']:near(lost,0.,0.,'lag release disabled')
   A,B,f=aa,bb,f2
  near(endsec,z['accepted'],1e-8,'elapsed');near(f,z['frost'],1e-16,'final frost')
  if name=='none':near(z['netWater'],oldruns['opening-conditional']['netWaterToB'],3e-13,'Q231 zero-capture parity');near(z['netDry'],oldruns['opening-conditional']['netDryToB'],3e-13,'Q231 dry parity')
 for name in ('dry','undersaturated','mineral','warm-fast'):near(results[name]['frost'],0.,1e-16,'zero wall ice')
 near(results['seed-1.0']['netWater'],0.,1e-14,'closed seed no water');near(results['seed-1.0']['netDry'],0.,1e-14,'closed seed no dry');ck(results['seed-0.99']['failure'] is not None,'near plug fail closed')
 ck(results['full']['frost']>0 and results['full']['geometry'][2]<1,'supersaturation restriction');ck(results['warm-lag']['frost']>0,'conditional warm frost retained');ck(abs(results['full']['frost']-results['full-refined']['frost'])/results['full-refined']['frost']<.01,'opening refinement');ck(abs(results['warm-lag']['frost']-results['warm-refined']['frost'])/results['warm-refined']['frost']<.03,'warm refinement')
 (P/'verification.json').write_text(json.dumps(dict(assertions=N,passAll=True,worst=dict(worst),cases=len(results)),indent=2)+'\n');print('PASS',N,dict(worst))
if __name__=='__main__':main()
