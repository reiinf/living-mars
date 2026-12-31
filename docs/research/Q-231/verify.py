"""Independent archived state and transfer ledgers, geometry and tag bounds."""
from model import *
import json,hashlib,time
from collections import defaultdict
J=json.loads((P/'results.json').read_text());SKEY=tuple(J['stateKeys']);FKEY=tuple(J['fluxKeys']);count=0;worst=defaultdict(float);ld=np.longdouble

def chk(test,key='assert'):
 global count
 count+=1
 if not test:raise AssertionError(key)
def close(a,b,tol,key):
 a,b=np.asarray(a,ld),np.asarray(b,ld);r=float(np.max(abs(a-b)));worst[key]=max(worst[key],r);chk(r<=tol,(key,r,tol,a,b))
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def sx(v):return dict(zip(SKEY,map(float,v)))
# Independent extended precision MK caloric/saturation derivative, Q218
# pressure reference and entropy gauge, no use of phase() as an oracle.
def prim(t,k):
 t=ld(t)
 if k=='ice':return ld('9.550426')-ld('5723.265')/t+ld('3.53068')*np.log(t)-ld('.00728332')*t,ld('5723.265')/(t*t)+ld('3.53068')/t-ld('.00728332')
 a=ld('54.842763')-ld('6763.22')/t-ld('4.210')*np.log(t)+ld('.000367')*t;b=ld('53.878')-ld('1331.22')/t-ld('9.44523')*np.log(t)+ld('.014025')*t;da=ld('6763.22')/(t*t)-ld('4.210')/t+ld('.000367');db=ld('1331.22')/(t*t)-ld('9.44523')/t+ld('.014025');z=np.tanh(ld('.0415')*(t-ld('218.8')))
 return a+z*b,da+ld('.0415')*(1-z*z)*b+z*db
SHIFT=prim(TM,'ice')[0]-prim(TM,'liquid')[0]
def lg(t,k):return prim(t,k)[0]+(SHIFT if k=='liquid'else 0.)
def hv(t):return ld(CPV)*ld(t)+ld(old.OFF)
def hc(t,k):return hv(t)-ld(RV)*ld(t)**2*prim(t,k)[1]
def sv(t,pv):return ld(CPV)*np.log(ld(t)/TM)-ld(RV)*np.log(ld(pv)/PR)
def sc(t,k):return sv(t,np.exp(lg(t,k)))-(hv(t)-hc(t,k))/ld(t)
def mu(t):
 # Eq.(4) with independent longdouble exponents; Table 6 check below.
 t=ld(t);z=t**(ld(1)/3);co=[ld(s)for s in ('1749.354893188350','-369.069300007128','5423856.34887691','-2.21283852168356','-269503.247933569','73145.021531826','5.34368649509278')]
 return ld('.0010055')*np.sqrt(t)/(co[0]+co[1]*t**(ld(1)/6)+co[2]*np.exp(co[3]*z)+(co[4]+co[5]*z)*np.exp(-z)+co[6]*np.sqrt(t))

def check_state(s):
 T,d,w,U,V,C,Vg,pd,pv,P0,v,i,l,H,S,xv=[s[k]for k in SKEY]
 chk(LO<=T<=HI and 50<=P0<=50000 and min(v,i,l)>=0 and d>0,'state domain');close(v+i+l,w,2e-13,'phase water');close(Vg+i/917+l/1000,V,1e-14,'geometry');close(pd+pv,P0,1e-9,'P sums');close(d*R*T/Vg,pd,2e-8,'dry partial');close(v*RV*T/Vg,pv,2e-8,'vapor partial');close(pv/P0,xv,1e-13,'mole fraction')
 u=ld(C)*T+ld(d)*(CP-R)*T+ld(v)*(hv(T)-RV*ld(T))+ld(i)*(hc(T,'ice')-PR/917)+ld(l)*(hc(T,'liquid')-PR/1000)
 entropy=ld(C)*np.log(ld(T)/TM)+ld(d)*(CP*np.log(ld(T)/TM)-R*np.log(ld(pd)/PR))+(ld(v)*sv(T,pv)if v else 0)+(ld(i)*sc(T,'ice')if i else 0)+(ld(l)*sc(T,'liquid')if l else 0)
 close(u,U,max(3e-7,1.5e-14*abs(U)),'U reconstruct');close(ld(U)+ld(P0)*V,H,3e-7,'H reconstruct');close(entropy,S,max(3e-8,1.5e-14*abs(S)),'S reconstruct')
 for m,k,vol in ((i,'ice',1/917),(l,'liquid',1/1000)):
  if m:
   chem=ld(RV)*T*(np.log(ld(pv))-lg(T,k))-(ld(P0)-PR)*vol;close(chem,0.,5e-5,'phase affinity')
 if i and l:close(ld(RV)*T*(lg(T,'liquid')-lg(T,'ice'))+(ld(P0)-PR)*(1/1000-1/917),0.,5e-5,'two-phase potential')
 return entropy

def independent_flow(A,B,e,dt,adv):
 if e['count']==0:return 0.,0.,0.,0.,0.,0.,0.,0.,0.,0.
 Pa,Pb=A['P'],B['P'];Ta,Tb=A['T'],B['T'];T=.5*(Ta+Tb);Pm=.5*(Pa+Pb);r=e['r'];L=e['L'];N=e['count'];area=N*math.pi*r*r;vis=float(mu(T)*e['muScale']);D0=1.654e-5*(T/273.15)**1.5*101300/Pm
 nrate=N*math.pi*r**4*(Pa**2-Pb**2)/(16*vis*L*RU*T) if e['adv'] else 0.
 kn=9e-6*(max(Ta,Tb)/200)*(600/min(Pa,Pb))/r;speed=abs(nrate)*RU*max(Ta,Tb)/(min(Pa,Pb)*area);src=A if nrate>=0 else B
 rho=max((A['d']+A['v'])/A['Vg'],(B['d']+B['v'])/B['Vg']);re=rho*speed*2*r/vis;gasr=(src['d']*R+src['v']*RV)/(src['d']+src['v']);gascp=(src['d']*CP+src['v']*CPV)/(src['d']+src['v']);ma=speed/math.sqrt(gascp/(gascp-gasr)*gasr*min(Ta,Tb))
 if adv:dn=nrate*dt;dd=dn*(1-src['xv'])*MD;dw=dn*src['xv']*MW
 else:dn=area/L*D0*Pm/(RU*T)*(A['xv']-B['xv'])*dt if e['diff']else 0.;dd=-dn*MD;dw=dn*MW
 donorD=A if dd>=0 else B;donorW=A if dw>=0 else B;H=dd*CP*donorD['T']+dw*hv(donorW['T'])
 chk(kn<=.01+1e-12 and re<=1000 and ma<=.1 and .05*re*2*r<=L and L>=20*r,'transport regime');chk(abs(dd)<=.05*donorD['d']+1e-14 and abs(dw)<=.05*donorW['v']+1e-14,'finite donor');chk(max(Pa,Pb)/min(Pa,Pb)<=1.2 and abs(Ta-Tb)<=15 and max(A['xv'],B['xv'])<=(.25 if e['wideProxy'] else .02),'temperature/pressure/mix regime')
 # independent sampled phase-pressure wall profile. This is diagnostic only.
 x=np.linspace(0,1,65);pp=np.sqrt((1-x)*Pa**2+x*Pb**2);tt=(1-x)*Ta+x*Tb
 es=np.exp(np.array([lg(float(t),'ice' if t<=TM else 'liquid')+(p0-PR)*(1/917 if t<=TM else 1/1000)/(RV*t)for t,p0 in zip(tt,pp)],ld));xx=src['xv'];yr=(1-x)*A['xv']+x*B['xv']
 wr=max(float(max(xx*pp/es)) if e['adv']else 0.,float(max(yr*pp/es)) if e['diff']else 0.)
 if e['wall']=='strict-linear-wall':chk(wr<=1.00001+1e-10,'wall guard')
 return dn,dd,dw,float(H),vis,kn,re,ma,wr,D0

def tag_verify(oldtag,newtag,ma,mb,dm):
 lo,hi,mix,total=oldtag;outlo,outhi,outmix,outtotal=newtag
 close(total,outtotal,0.,'tag total fixed');chk(0<=outlo<=outhi+1e-12 and outlo-1e-12<=outmix<=outhi+1e-12 and outhi<=mb+dm+1e-12,'tag bounds')
 # Enumerate both extremes, then both endpoints of allocation interval.
 cand=[]
 for t in (lo,hi):
  if dm>=0:
   donor=total-t;ship_min=max(0.,dm-(ma-donor));ship_max=min(dm,donor);cand += [t+ship_min,t+ship_max]
  else:
   m=-dm;ship_min=max(0.,m-(mb-t));ship_max=min(m,t);cand += [t-ship_max,t-ship_min]
 close(min(cand),outlo,2e-12,'tag min enclosure');close(max(cand),outhi,2e-12,'tag max enclosure')
 exp=mix+dm*(total-mix)/ma if dm>=0 else mix+dm*mix/mb;close(exp,outmix,2e-13,'conditional mixed tag')

def audit_pair(A,B,a,b,dd,dw,H):
 close(A['d']-dd,a['d'],2e-13,'transaction dry A');close(B['d']+dd,b['d'],2e-13,'transaction dry B');close(A['w']-dw,a['w'],2e-13,'transaction water A');close(B['w']+dw,b['w'],2e-13,'transaction water B');close(A['U']-H,a['U'],3e-7,'transaction U A');close(B['U']+H,b['U'],3e-7,'transaction U B')
 close([A['V'],A['C'],B['V'],B['C']],[a['V'],a['C'],b['V'],b['C']],2e-15,'fixed volume/capacities')

def main():
 # Check true primary numerical verification values instead of using proxy
 # constants as measurements of cold mixed gas.
 close(mu(100),5.3757e-6,5e-11,'NIST Table6 100K');close(mu(2000),66.079e-6,5e-10,'NIST Table6 2000K');close(mu(240),12.09e-6,5e-9,'NIST Table8 240K');close(mu(300),14.99e-6,5e-9,'NIST Table8 300K')
 for f,h in J['sourceSHAs'].items():chk(sha(D/f)==h,('source hash',f))
 for label,m in J['banks'].items():
  ar=np.load(D/m['archive']);Q,S,y=(ar['Q'],ar['S'],ar['y']) if label=='q214-opening'else (ar['steps_Q'][-1],ar['steps_S'][-1],ar['steps_y'][-1]);a,b=m['a'],m['b'];close([a['d'],a['w'],a['U']],y,0.,'pore archive actual');close(m['surface']['F'],S[0,0],0.,'surface archive F');close(m['surface']['storedE'],S[0,1],0.,'surface archive E');ga=m['archivedAir'];row=np.array(ga['row']);rem=np.array(ga['remainingRow']);close(row,Q[0,0],0.,'lower archived row');d,v,H=ga['gasDebit'];Ta,Pa,pv=ga['T'],ga['P'],ga['pv'];close(d,(Pa-pv)*.1/(R*Ta),2e-15,'escrow dry from pressure');close(v,pv*.1/(RV*Ta),2e-15,'escrow vapor from pressure');close(row[[0,5,6]]-rem[[0,5,6]],[d+v,v,v],2e-12,'finite lower row debit');close(row[4]-rem[4],H,1e-7,'lower enthalpy debit');close(row[1:4]-rem[1:4],ga['gasMomentum'],1e-10,'gas momentum escrow')
  close(b['d'],d,0.,'receiver dry only escrow');close(b['w'],m['surface']['F']+v,1e-13,'receiver water only escrow/surface');close(b['U'],ga['gasU']+m['surface']['U'],1e-8,'receiver U');close(b['U']+m['fixedOutsideOffset'],H+S[0,1],1e-7,'outside gauge offset not heat');chk(m['receiverEntropyGain']>=-1e-8,'receiver opening phase entropy');check_state(m['openingA']);check_state(m['openingB'])
 totalsteps=0;reports=[]
 for r in J['runs']:
  f=P/r['archive'];chk(sha(f)==r['archiveSHA'],('archive hash',r['case']));e=r['tube'];z=np.load(f);n=r['steps'];chk(len(z['flux'])==n,'steps count');A=sx(z['A0']);B=sx(z['B0']);oldA,oldB=A,B;tags=z['tags0'];gross=np.zeros((2,2,2));SA0,SB0=check_state(A),check_state(B);minS=0.
  for i,fr in enumerate(z['flux']):
   x=dict(zip(FKEY,map(float,fr)));dt=x['dt'];AA,BB=sx(z['advA'][i]),sx(z['advB'][i]);DA,DB=sx(z['diffA'][i]),sx(z['diffB'][i]);a,b=sx(z['A'][i]),sx(z['B'][i]);seq=[(A,B,AA,BB,'adv'),(AA,BB,DA,DB,'diff')]
   s0=check_state(A)+check_state(B)
   for k,(A0,B0,a0,b0,key) in enumerate(seq):
    nd,dd,dw,H,vis,kn,re,ma,wr,D0=independent_flow(A0,B0,e,dt,k==0)
    close([nd,dd,dw],[x[key+'_dn'],x[key+'_dd'],x[key+'_dw']],2e-15,'gas flow');close(H,x[key+'_H'],2e-8,'upstream packet H');close([vis,kn,re,ma,wr],[x[key+'_mu'],x[key+'_Kn'],x[key+'_Re'],x[key+'_Ma'],x[key+'_wall']],1e-8,'transport diag')
    if k==1:close(D0,x['diff_D'],1e-10,'D12')
    audit_pair(A0,B0,a0,b0,dd,dw,H);s1=check_state(a0)+check_state(b0);ds=s1-s0;close(ds,x[key+'_DS'],1e-7,'entropy ledger');chk(ds>=-2e-8,'gas entropy');minS=min(minS,float(ds));s0=s1
    tag_verify(tags[0],z['tags'][i,k,0],A0['w'],B0['w'],dw);tag_verify(tags[1],z['tags'][i,k,1],A0['d'],B0['d'],dd);tags=z['tags'][i,k]
    for m,vv in enumerate((dd,dw)):gross[k,m,0 if vv>=0 else 1]+=abs(vv)
   heat=r['K']*dt*(DA['T']-DB['T']);close(heat,x['heat'],1e-8,'inherited K finite heat');audit_pair(DA,DB,a,b,0.,0.,heat);ds=check_state(a)+check_state(b)-s0;close(ds,x['heatDS'],1e-7,'heat entropy ledger');chk(ds>=-2e-8,'heat entropy');minS=min(minS,float(ds));A,B=a,b;totalsteps+=1
   close(A['w']+B['w'],oldA['w']+oldB['w'],3e-12,'whole water');close(A['d']+B['d'],oldA['d']+oldB['d'],2e-13,'whole dry');close(A['U']+B['U'],oldA['U']+oldB['U'],1e-5,'whole energy')
  close(np.sum(z['flux'][:,0]),r['acceptedSeconds'],1e-8,'elapsed');close(gross,r['gross'],2e-12,'gross signed exchanges');close(B['w']-oldB['w'],r['netWaterToB'],2e-13,'net surface water');close(B['d']-oldB['d'],r['netDryToB'],2e-13,'net dry');close(tags,r['tagFinal'],2e-13,'final tags');chk(n>0 or r['failure'] is not None,'zero path explicit reason')
  # Whole entropic gain checked with independent initial/final equation.
  close(check_state(A)+check_state(B)-SA0-SB0,r['entropyGain'],2e-7,'whole entropy');reports.append(dict(case=r['case'],n=n,minIndependentStepDS=minS))
 # Warm thermal-only branch, all source/receiver material kept fixed and
 # no energy inserted. Both full finite equilibria independently checked.
 w=J['warm'];check_state(w['initialA']);check_state(w['initialB']);whole=w['wholeFiniteEquilibrium'];gas=w['gasOnlyFiniteEquilibrium'];check_state(whole);check_state(gas);check_state(w['gasOnlyInitialB'])
 for out,B in ((whole,w['initialB']),(gas,w['gasOnlyInitialB'])):
  A=w['initialA'];close(out['U'],A['U']+B['U'],3e-7,'warm total energy');close(out['w'],A['w']+B['w'],2e-13,'warm water');close(out['d'],A['d']+B['d'],2e-13,'warm dry');close(out['V'],A['V']+B['V'],2e-13,'warm combined volume');close(out['C'],A['C']+B['C'],2e-13,'warm actual finite capacities');chk(out['S']>=A['S']+B['S'],'warm equilibrium entropy')
 thermalSteps=0;thermalResults=[]
 for th in (w['thermal'],w['thermalRefined']):
  f=P/th['archive'];chk(sha(f)==th['sha'],'thermal SHA');z=np.load(f);A=sx(z['A0']);B=sx(z['B0']);firstFrozen=None;firstWide=None;firstNarrow=None
  for i,(time,heat,ds) in enumerate(z['flux']):
   dt=time-(z['flux'][i-1,0]if i else 0.);a,b=sx(z['A'][i]),sx(z['B'][i]);close(heat,th['K']*dt*(A['T']-B['T']),1e-8,'warm actual heat');audit_pair(A,B,a,b,0.,0.,heat);dS=check_state(a)+check_state(b)-check_state(A)-check_state(B);close(dS,ds,1e-7,'warm entropy reconstruct');chk(dS>=-2e-8,'warm entropy')
   if a['l']==0 and A['l']>0 and firstFrozen is None:firstFrozen=time
   if firstWide is None or firstNarrow is None:
    # Independently reproduce kinematic guards (no wall frost in this
    # guard-only eligibility test) without using coefficients().
    pmin=min(a['P'],b['P']);pa,pb=a['P'],b['P'];ta,tb=a['T'],b['T'];T=.5*(ta+tb);kn=9e-6*max(ta,tb)/200*(600/pmin)/.00025;L=J['banks']['q208-mineral']['x']['path'];r=.00025;area=math.pi*r*r;vis=float(mu(T));nd=math.pi*r**4*(pa*pa-pb*pb)/(16*vis*L*RU*T);speed=abs(nd)*RU*max(ta,tb)/(pmin*area);src=a if nd>=0 else b;rr=(src['d']*R+src['v']*RV)/(src['d']+src['v']);cc=(src['d']*CP+src['v']*CPV)/(src['d']+src['v']);ma=speed/math.sqrt(cc/(cc-rr)*rr*min(ta,tb));re=max((a['d']+a['v'])/a['Vg'],(b['d']+b['v'])/b['Vg'])*speed*2*r/vis
    common=max(pa,pb)/pmin<=1.2 and abs(ta-tb)<=15 and kn<=.01 and L>=20*r and area*L<=.01*min(a['Vg'],b['Vg']) and re<=1000 and .05*re*2*r<=L and ma<=.1
    if common and min(ta,tb)>=238.15 and max(a['xv'],b['xv'])<=.25 and firstWide is None:firstWide=time
    if common and min(ta,tb)>=190 and max(a['xv'],b['xv'])<=.02 and firstNarrow is None:firstNarrow=time
   A,B=a,b;thermalSteps+=1
  close(firstFrozen,th['firstAllFrozen']['t'],0.,'first fully frozen');close(firstWide,th['firstWideProxyEligible']['t'],0.,'first wide support');chk(firstNarrow is None and th['firstKineticallyEligible'] is None,'no narrow support')
  thermalResults.append(dict(dt=th['dt'],firstFrozen=firstFrozen,firstWide=firstWide,finalT=[A['T'],B['T']]))
 chk(whole['l']==0 and gas['l']>0,'finite contact distinction')
 # Refinement must actually increase step count; strict guard not silently
 # converted to closed result as a successful vent.
 runs={r['case']:r for r in J['runs']};chk(runs['opening-refined']['steps']>runs['opening-conditional']['steps'],'real step refinement')
 for case in ('opening-wall-strict','opening-measured','none-conditional','warm-wide-wall-strict'):
  rr=runs[case];chk(rr['steps']==0 and rr['failure'] is not None,'strict reject '+case)
  a,b=rr['initialA'],rr['initialB'];e=rr['tube'].copy()
  if 'wall-strict' in case:
   e['wall']='conditional-open';wr=independent_flow(a,b,e,0.,True)[8];chk(wr>1.00001,'strict wall first diagnostic')
  elif case=='opening-measured':chk(max(a['P'],b['P'])>5899.,'actual measurement domain exceeded')
  else:
   # independently calculate the failed entrance/Mach criterion without
   # running a fictitious unsupported flow.
   T=.5*(a['T']+b['T']);rrad=e['r'];pa,pb=a['P'],b['P'];vis=float(mu(T));nd=math.pi*rrad**4*(pa*pa-pb*pb)/(16*vis*e['L']*RU*T);speed=abs(nd)*RU*max(a['T'],b['T'])/(min(pa,pb)*math.pi*rrad**2);rho=max((a['d']+a['v'])/a['Vg'],(b['d']+b['v'])/b['Vg']);Re=rho*speed*2*rrad/vis;src=a if nd>=0 else b;rg=(src['d']*R+src['v']*RV)/(src['d']+src['v']);cp=(src['d']*CP+src['v']*CPV)/(src['d']+src['v']);Ma=speed/math.sqrt(cp/(cp-rg)*rg*min(a['T'],b['T']));chk(Re>1000 or .05*Re*2*rrad>e['L'] or Ma>.1,'none tube guard cause')
 q225result=json.loads((D/'Q-225/results.json').read_text());qstates={z['P']:z['state']for z in q225result['releases']if z['mode']=='reversible'}
 for rr in J['lowPApplicability']:
  a=qstates[rr['P']];close([a['T'],a['xv']],[rr['T'],rr['xvap']],0.,'Q225 exact low pressure screen');kn=9e-6*a['T']/200*600/a['P']/.00025;close(kn,rr['KnRadiusProxy'],1e-14,'low pressure Kn');chk(kn>.01 and a['xv']>.25 and not rr['strictFlowSupported'],'strict low pressure tube unsupported')
 result=dict(status='PASS',checks=count,counts=dict(transportSteps=totalsteps,warmThermalSteps=thermalSteps),worst=dict(worst),reports=reports,thermalResults=thermalResults)
 (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2,allow_nan=False))
if __name__=='__main__':main()
