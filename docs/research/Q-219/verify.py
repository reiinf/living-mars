"""Independent archive and thermodynamic verification using original vector
Q45 backend, not Q219 contact solver. Selected controls use full replay.
"""
from model import *
import dataclasses,hashlib,json
from collections import defaultdict
A=load('q219_independent_thermo','Q-45/thermo/thermo.py')
J=json.loads((P/'results.json').read_text());count=0;worst=defaultdict(float)
def chk(test,key='assert'):
 global count
 count+=1
 if not test:raise AssertionError(key)
def close(a,b,absval,rel=0.,key='close'):
 global count
 a=np.asarray(a,dtype=np.longdouble);b=np.asarray(b,dtype=np.longdouble);rr=np.max(np.abs(a-b));lim=absval+rel*np.max(np.abs(b));worst[key]=max(worst[key],float(rr));chk(rr<=lim,(key,float(rr),float(lim),a,b))
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()

def entropy(T,I,L,V=0.,d=0.,pv=0.,pd=0.,Cs=0.):
 # Q45 backend independent vector partial pressure correction, no Q219 sv/sc.
 base=np.longdouble(Cs)*np.log(np.longdouble(T)/p.tref)
 for mass,name,part,Rgas in ((I,'ice',0.,0.),(L,'liquid',0.,0.),(V,'vapour',pv,p.Rv),(d,'dry',pd,p.R)):
  if mass:
   v=np.longdouble(A.phase_entropy(T,name,p));v-=np.longdouble(Rgas)*np.log(np.longdouble(part)/A.psat(p.tref,'ice')) if Rgas else 0.
   base+=np.longdouble(mass)*v
 return base

def check_state(r):
 c=Contact(**{k:r[k] for k in ('F','E','W','H','d','P','Cs')});s=r['surface'];a=r['air'];T1,T2=s['T'],a['T'];W=c.W;d=c.d
 close(s['I']+s['L'],c.F,5e-14,key='surface stock');close(a['I']+a['L']+a['V'],W,5e-14,key='gas stock');chk(min(s['I'],s['L'],a['I'],a['L'],a['V'])>=0,'nonnegative stocks')
 chk((T1<=TM+1e-10 or s['I']==0) and (T1>=TM-1e-10 or s['L']==0),'surface stable phase');chk((T2<=TM+1e-10 or a['I']==0) and (T2>=TM-1e-10 or a['L']==0),'air stable phase')
 h=lambda t,k:np.longdouble(A.phase_enthalpy(t,k,p))
 Es=c.Cs*np.longdouble(T1)+sum(np.longdouble(s[k])*h(T1,n) for k,n in [('I','ice'),('L','liquid')] if s[k]);Ha=np.longdouble(p.cp)*d*T2+sum(np.longdouble(a[k])*h(T2,n) for k,n in [('I','ice'),('L','liquid'),('V','vapour')] if a[k])
 close(Es,c.E,3e-6,key='surface energy');close(Ha,c.H,3e-5,key='air enthalpy');vp=c.P*RV*a['V']/(R*d+RV*a['V']);close(vp,a['pv'],3e-11,key='vapor pressure');close(a['pd']+a['pv'],c.P,1e-10,key='pressure total')
 es=float(A.psat(T2,'ice' if T2<=TM else 'liquid'));chk(vp<=es+1e-8,'air not supersaturated')
 if a['I']+a['L']>0:close(vp,es,3e-8,key='air coexistence saturation')
 if c.F>0:chk(float(A.psat(T1,'ice' if T1<=TM else 'liquid'))<c.P,'boiling guard')
 Ss=entropy(T1,s['I'],s['L'],Cs=c.Cs);Sa=entropy(T2,a['I'],a['L'],a['V'],d,a['pv'],a['pd']);close(Ss+Sa,r['S'],1e-8,key='entropy reconstruction');return c,Ss+Sa

def main():
 for name,h in J['archives'].items():chk(sha(D/name)==h,('archive SHA',name))
 # All 1440 actual Q214 newly calculated cold surface banks and the exact
 # archived originals: scalar Q182 root bitwise; Q45 vector decoder close.
 actual=0
 for label in ('shallow','middle'):
  for f in sorted((D/'Q-214').glob(label+'-*.npz')):
   ps=np.load(f)
   for ss in ps['S']:
    F,E=ss[0,:2];nw=surface(F,E);old=brentq(lambda t:CS*t+F*q.hc(t,'ice')-E,LO,TM,xtol=1e-10);chk(nw.T==old and nw.L==0,'actual cold bitwise');actual+=1
 # For plateau, original Q45 independent full decoder already supported it.
 for cc in J['cycles']:
  F=cc['F'];last=None
  for rr in cc['rows']:
   E=rr['E'];s=np.array([[F,E,200*q.CD,0.]])
   t,_,L=g.surface_decode(s,p,CS,q.CD);close(t[0],rr['Ts'],1e-9,key='Q45 scalar/vector T');close(L[0],rr['L'],3e-12,key='Q45 scalar/vector L')
   close(rr['I']+rr['L'],F,1e-14,key='cycle mass');close(entropy(rr['Ts'],rr['I'],rr['L'],Cs=CS),rr['S'],1e-8,key='cycle entropy')
   if last is not None:close(E-last,rr['externalHeat'],1e-8,key='cycle input heat')
   last=E
  close(sum(r['externalHeat'] for r in cc['rows']),0.,1e-8,key='cycle returned heat')
 # Exact preQ/preS original archive replay, independent ledger reconstruction
 # at every step. This intentionally does not rerun Q164 atmospheric stage.
 a=np.load(D/'Q-182/sealed.npz');oldy=a['y'].copy();oldc=0
 for rr in J['sealedReplays']:
  n=rr['index'];pre=a['steps_preS'][n];F=float(pre[0,0]);E=float(pre[0,1]);y=oldy.copy();dt=float(a['records'][n,0]);t=0.
  for _ in range(math.ceil(dt/10.)):
   h=min(10.,dt-t)
   if h<=0:break
   aa=q.v.phase(*y,float(J['opening'][0]['V']));Ts=brentq(lambda T:CS*T+F*q.hc(T,'ice')-E,LO,TM,xtol=1e-10);flux=float(J['opening'][0]['K'])*h*(Ts-aa[0]);y[2]+=flux;E-=flux;t+=h;oldc+=1
  close(y,a['steps_y'][n],2e-7,key='Q176 independent cold y');close(E,a['steps_s'][n,0,1],2e-7,key='Q176 independent cold E');chk(rr['oldNewArchiveBitwise'],'recorded exact replay');chk(np.array_equal(rr['endingY'],a['steps_y'][n]),'cold archive exact y');chk(rr['endingE']==a['steps_s'][n,0,1],'cold archive exact E');oldy=a['steps_y'][n].copy()
 # Isobaric path checks: mass, enthalpy, finite donor, exact transfer
 # enthalpy, independent entropy at each heat and vapor substep.
 summaries=[];npath=0
 for file in sorted(P.glob('path-*.json')):
  j=json.loads(file.read_text());rs=j['rows'];trans=j['trans'];start,S0=check_state(rs[0]);before,Sb=start,S0;gross=0.;out=0.;minHeat=1e99;minMass=1e99
  for b,r,st in zip(rs,rs[1:],trans):
   after,Sa=check_state(r);qheat=st['heat'];m=st['waterToAir'];h=m*0
   mid=Contact(before.F,before.E-qheat,before.W,before.H+qheat,before.d,before.P,before.Cs)
   ss,aa=mid.decode();SM=entropy(ss.T,ss.I,ss.L,Cs=mid.Cs)+entropy(aa.T,aa.I,aa.L,aa.V,mid.d,aa.pv,aa.pd)
   h=float(A.phase_enthalpy(ss.T if m>=0 else aa.T,'vapour',p))*m
   close(qheat,st['dt']*j['K']*(ss.T-aa.T),2e-7,key='implicit heat Eq');close(h,st['vapourEnthalpy'],1e-8,key='donor gas h')
   chk(-aa.V-1e-14<=m<=mid.F+1e-14,'finite vapor/condensed donor');close(after.F,before.F-m,5e-14,key='water surface delta');close(after.W,before.W+m,5e-14,key='water gas delta');close(after.E,before.E-qheat-h,3e-8,key='E surface transaction');close(after.H,before.H+qheat+h,3e-7,key='H air transaction')
   close(after.W+after.F,start.W+start.F,1e-12,key='total water path');close(np.longdouble(after.E)+after.H,np.longdouble(start.E)+start.H,3e-4,key='total H path')
   chk(SM-Sb>=-5e-8,'heat entropy');chk(Sa-SM>=-5e-8,'mass entropy');close(Sa-Sb,st['dS'],1e-8,key='total entropy path')
   if m!=0:
    es=float(A.psat(ss.T,'ice' if ss.T<=TM else 'liquid'));chk(m*(es-aa.pv)>=0,'correct vapor direction')
    ds=(float(A.psat(r['surface']['T'],'ice' if r['surface']['T']<=TM else 'liquid'))-r['air']['pv'])*(1 if m>0 else -1);chk(ds>=-1e-7,'no overshoot')
   gross+=max(m,0.);out+=max(-m,0.);minHeat=min(minHeat,float(SM-Sb));minMass=min(minMass,float(Sa-SM));before,Sb=after,Sa;npath+=1
  summaries.append(dict(file=file.name,steps=len(trans),openingHeat=j['openingHeat'],opening=rs[0]['surface'],final=rs[-1]['surface'],grossEvap=gross,grossDeposit=out,finalGasIce=rs[-1]['air']['I'],initialGasIce=rs[0]['air']['I'],minHeatDS=minHeat,minVaporDS=minMass))
 # Independent Q218 equation reconstruction at every warm sealed sample;
 # pressure-corrected saturation coexistence and finite U uses backend h.
 sealS=[];nseal=0
 pore=load('q219_verify_q218','Q-218/model.py')
 def pp_entropy(ph,d):
  T,v,i,l,Vg,pd,pv=ph
  # Q218 entropy gauge uses TM and reference PR; same entropy differences
  # as Q45 except condensate entropy includes water reference gauge. Since
  # total water and dry masses fixed, compare differences only.
  def sv(t,pp):return p.cpv*np.log(np.longdouble(t)/TM)-RV*np.log(np.longdouble(pp)/pore.PR)
  s=d*(p.cp*np.log(np.longdouble(T)/TM)-R*np.log(np.longdouble(pd)/pore.PR))
  if v:s+=v*sv(T,pv)
  for m,k in ((i,'ice'),(l,'liquid')):
   if m:
    # Model uses slight shifted metastable crossing near TM; scalar log sat
    # and hc continued on both sides only in tiny coexistence interval.
    es=q.sat(T,k);lat=q.hv(T)-q.hc(T,k);s+=m*(sv(T,es)-lat/T)
  return s
 for f in sorted(P.glob('seal-*.json')):
  j=json.loads(f.read_text());E=j['openingE'];y=np.array(j['openingY']);ph=np.array(j['openingPore']);Ts=surface(j['F'],E).T;s=S_surface(j['F'],E)+pp_entropy(ph,y[0]);minDS=1e99;H0=np.longdouble(E)+y[2]
  for rr in j['history']:
   close(rr['heat'],j['K']*rr['dt']*(Ts-ph[0]),2e-9,key='sealed explicit heat');yy=np.array(rr['y']);p1=np.array(rr['pore']);Te,v,i,l,Vg,pd,pv=p1
   close(yy[:2],y[:2],0.,key='sealed unchanged stocks');close(v+i+l,yy[1],1e-13,key='sealed water');close(Vg+i/pore.RI+l/pore.RL,j['V'],2e-16,key='sealed volume');close(pd,yy[0]*R*Te/Vg,2e-8,key='sealed dry pressure');close(pv,v*RV*Te/Vg,2e-8,key='sealed vapor pressure')
   E1=yy[0]*(p.cp-R)*Te+v*(q.hv(Te)-RV*Te)+i*(q.hc(Te,'ice')-pore.PR/pore.RI)+l*(q.hc(Te,'liquid')-pore.PR/pore.RL)
   close(E1,yy[2],2e-5,key='sealed U');close(rr['E'],E-rr['heat'],2e-8,key='sealed surface transfer');close(yy[2],y[2]+rr['heat'],2e-8,key='sealed pore transfer');close(np.longdouble(rr['E'])+yy[2],H0,2e-7,key='sealed total H+U')
   Sn=S_surface(j['F'],rr['E'])+pp_entropy(p1,yy[0]);chk(Sn-s>=-1e-7,'sealed entropy');close(Sn-s,rr['dS'],1e-7,key='sealed entropy delta');minDS=min(minDS,float(Sn-s));s=Sn;Ts=rr['Ts'];y=yy;E=rr['E'];ph=p1;nseal+=1
  sealS.append(dict(file=f.name,F=j['F'],steps=len(j['history']),openingHeat=j['openingHeat'],openingPoreHeat=j['openingPoreHeat'],finalSurfaceT=Ts,finalPoreT=ph[0],finalPoreLiquid=ph[3],finalSurfaceLiquid=j['history'][-1]['Ls'],minDS=minDS))
 # Guard controls from actual archive, actual pressure, exact dry and
 # negative/nonfinite invalid stocks. Candidate must never mutate input.
 for v in J['guards']:
  ps=float(A.psat(v['T'],'liquid'));chk(v['accepted']==(ps<v['pressure']),'guard from independent saturation')
 for args in ((-1.,CS*200),(0.,CS*154),(0.,CS*311),(0.,float('nan'))):
  try:surface(*args)
  except ValueError:chk(True)
  else:raise AssertionError('unsupported surface accepted')
 chk(surface(0.,CS*280,pressure=1.).T==280.,'dry low pressure')
 report=dict(status='PASS',checks=count,counts=dict(actualCold=actual,independentColdMicros=oldc,pathSteps=npath,sealedWarmSteps=nseal),worst=dict(worst),paths=summaries,seals=sealS)
 (P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
if __name__=='__main__':main()
