"""Independent Q81 finite local/integrated energy, transport and collapse controls."""
from pathlib import Path
import sys,importlib.util,hashlib,json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import bisect
P=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q81_verify',P/'model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);q70=m.q70
rng=np.random.default_rng(8154);st=dict(phaseCases=0,phaseMassMax=0.,gasMax=0.,frostMassMax=0.,temperatureMax=0.,phaseEnergyMax=0.,fullEnergyMax=0.,upperStockDelta=0.,inertStockDelta=0.,verticalCases=0.,verticalRelative=0.,verticalGross=0.,fastPartition=0.,fastComposition=0.,horizontalCases=0.,horizontalCollapseRelative=0.,horizontalRelative=0.,radiationCases=0.,radiationCollapseWm2=0.,radiationClosureWm2=0.,hydroCases=0,hydroPotentialAbsJm2=0.,hydroEnergyAbsJm2=0.,interfaceAbsJm2=0.)
# Independent constructed finite lower equilibria at known overburden and composition.
for j in range(160):
 n=int(rng.integers(3,25));il=rng.uniform(1,8,n);iu=rng.uniform(3,15,n);cu=rng.uniform(80,230,n);gamma=1.332;C=rng.uniform(3e5,2e6,n);Tl=rng.uniform(155,225,n);Tu=rng.uniform(155,250,n);c=rng.uniform(5,45,n);frost=rng.uniform(0,200,n);frost[rng.random(n)<.4]=0;tot=c+frost;old=rng.uniform(0,1,n)*tot;old[rng.random(n)<.1]=0;oldf=tot-old
 ps=m.G*(c+il+cu+iu);pc=ps*c/(c+gamma*il);T=np.asarray([bisect(lambda t:q70.log_sat(t)-np.log(x),85.,200.,xtol=1e-12) for x in pc]);T[frost==0]+=rng.uniform(1,20,int((frost==0).sum()));Un=C*(T-m.TR)+frost*q70.hs(T);U=Un-(frost-oldf)*q70.hg(Tl);A=np.stack((np.column_stack((old,il,(old+il)*q70.hg(Tl))),np.column_stack((cu,iu,(cu+iu)*q70.hg(Tu)))),axis=1)
 nn,B,mm,tt,dm,er,mr=m.local_phase(U,A,oldf,C,gamma);st['phaseCases']+=1;st['phaseMassMax']=max(st['phaseMassMax'],mr);st['gasMax']=max(st['gasMax'],float(np.max(abs(B[:,0,0]-c))));st['frostMassMax']=max(st['frostMassMax'],float(np.max(abs(mm-frost))));st['temperatureMax']=max(st['temperatureMax'],float(np.max(abs(tt-T))));st['phaseEnergyMax']=max(st['phaseEnergyMax'],er);st['fullEnergyMax']=max(st['fullEnergyMax'],float(np.max(abs(nn+B[:,:,2].sum(axis=1)-U-A[:,:,2].sum(axis=1)))));st['upperStockDelta']=max(st['upperStockDelta'],float(np.max(abs(B[:,1]-A[:,1]))));st['inertStockDelta']=max(st['inertStockDelta'],float(np.max(abs(B[:,:,1]-A[:,:,1]))));assert st['gasMax']<1e-8 and st['temperatureMax']<1e-8 and st['upperStockDelta']==0 and st['inertStockDelta']==0
# Exact zero lower CO2 stock, upper finite overburden, no ghostCO2 from upper.
A=np.array([[[0.,5.,5*q70.hg(195.)],[160.,5.,165*q70.hg(200.)]]]);C=np.array([1e6]);U=C*(190-m.TR);nn,B,mm,T,dm,er,mr=m.local_phase(U,A,np.zeros(1),C,1.332);assert np.array_equal(A,B) and mm[0]==0 and T[0]==190;st['zeroLowerCO2UpperIntact']=True
try:m.local_phase(np.array([-1e10]),np.array([[[20.,5.,25*q70.hg(195.)],[160.,5.,165*q70.hg(200.)]]]),np.zeros(1),C,1.332);raise AssertionError('lower bank exhaustion should reject')
except ValueError:st['depletionFailsClosed']=True
# Independent overburden check at realistic finite masses.
A=np.array([[[15.,5.,20*q70.hg(150.)],[170.,5.,175*q70.hg(150.)]]]);ss,tt,ps,pi,pc,pu,xc,xcol=m.vars(A,1.332);pWrong=m.G*20*15/(15+1.332*5);st['overburdenCheck']=dict(actualPs=float(ps[0]),actualPc=float(pc[0]),wrongPcLowerWeightOnly=pWrong,trueTf=float(q70.tf(pc)[0]),wrongTf=float(q70.tf(np.array([pWrong]))[0]));assert ps[0]==m.G*195 and pc[0]>pWrong
# 80 random vertical conservative donor pairs including independent fast partition/composition.
for j in range(80):
 n=12;c=rng.uniform(0,200,(n,2));i=rng.uniform(1,20,(n,2));c[rng.random(c.shape)<.2]=0;T=rng.uniform(100,300,(n,2));A=np.stack((c,i,(c+i)*q70.hg(T)),axis=2);f=.08;rates=rng.uniform(0,1e-3,n);B,er,gross,d,swap=m.vertical(A,10000.,f,rates,rates[::-1]);st['verticalCases']+=1;st['verticalRelative']=max(st['verticalRelative'],er);st['verticalGross']=max(st['verticalGross'],gross);assert np.min(B[:,:,:2])>=0
 BB,*_=m.vertical(A,1e9,f,1.,1.);mass=BB[:,:,:2].sum(axis=2);st['fastPartition']=max(st['fastPartition'],float(np.max(abs(mass[:,0]/mass.sum(axis=1)-f))));frac=BB/mass[:,:,None];st['fastComposition']=max(st['fastComposition'],float(np.max(abs(frac[:,0]-frac[:,1])/np.maximum(1,np.maximum(abs(frac[:,0]),abs(frac[:,1]))))));assert st['fastPartition']<1e-12 and st['fastComposition']<1e-12
 X,*_=m.vertical(A,10000.,f,0.,0.);assert np.array_equal(X,A)
# Actual Q75 horizontal packet operator collapse to one layer, arbitrary stratification.
F=q70.forcing(18,1374);grid=F['grid'];W=np.asarray([v['w'] for v in grid]);lat=np.asarray([v['lat'] for v in grid]);gamma=F['noncondensables']['n']/F['noncondensables']['b']
for j in range(40):
 n=18;c=rng.uniform(2,180,(n,2));i=rng.uniform(1,20,(n,2));T=rng.uniform(130,250,(n,2));A=np.stack((c,i,(c+i)*q70.hg(T)),axis=2);kb=(1e6,1e7)[j%2];kt=(0,1e6)[(j//2)%2];H=m.Horizontal(grid,kb,kt);m.bulk.BulkExchange.TRA=kt;Q=m.bulk.BulkExchange(grid,kb);B,er,gr=H.transfer(A,21600.);co,io,Eo,*_=Q.transfer(c.sum(axis=1),i.sum(axis=1),A[:,:,2].sum(axis=1),21600.);q=np.column_stack((co,io,Eo));got=B.sum(axis=1);ex=float(np.max(abs(q-got)/np.maximum(1,np.maximum(abs(q),abs(got)))));st['horizontalCases']+=1;st['horizontalCollapseRelative']=max(st['horizontalCollapseRelative'],ex);st['horizontalRelative']=max(st['horizontalRelative'],er);assert ex<1e-12
 # Equal-Ta radiation must exactly collapse to Q70 single-layer formula.
 Ta=rng.uniform(150,240,n);Ts=rng.uniform(140,260,n);A[:,:,2]=(c+i)*q70.hg(Ta[:,None]);frost=rng.uniform(0,300,n);solar=rng.uniform(0,300,n);surf,air,olr,ASR,res=m.radiation(Ts,np.column_stack((Ta,Ta)),A,frost,solar,W,lat,gamma);pcglob=m.q75.pressure(np.array(W@c.sum(axis=1)),np.array(W@i.sum(axis=1)),gamma)[1];pm=pcglob/100;tau=.004*(600 if pm<6 else pcglob)**.4551*(pm/6 if pm<6 else 1);alpha=2*(1-1/(1+.75*tau));frac=frost/(1+frost);alb_b=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);alb_i=np.where(lat>0,.39,.51);eps_i=np.where(lat>0,.84,.87);alb=alb_b+frac*(alb_i-alb_b);eps=.96+frac*(eps_i-.96);ASR0=(1-alb)*solar;LW=eps*m.SIG*Ts**4;dn=alpha*m.SIG*Ta**4;refl=(1-eps)*dn;olr0=(1-alpha)*(LW+refl)+dn;sensible=.1*(Ta-Ts);surf0=.92*ASR0+eps*dn-LW+sensible;air0=.08*ASR0+alpha*(LW+refl)-2*dn-sensible;st['radiationCases']+=1;st['radiationCollapseWm2']=max(st['radiationCollapseWm2'],float(max(np.max(abs(surf-surf0)),np.max(abs(air.sum(axis=1)-air0)),np.max(abs(olr-olr0)),np.max(abs(ASR-ASR0)))));st['radiationClosureWm2']=max(st['radiationClosureWm2'],res)
# Independent numerical pressure-coordinate integrals for actual mixture layer geometry.
for j in range(80):
 c=rng.uniform(3,160,(1,2));i=rng.uniform(1,15,(1,2));T=rng.uniform(110,260,(1,2));A=np.stack((c,i,(c+i)*q70.hg(T)),axis=2);ss,tt,ps,pi,pc,pu,nc,xcol=m.vars(A,gamma);z,pp,PV,U,G,E=m.geometry(A,gamma);s=ss[0];rr=q70.RT*(c[0]+gamma*i[0])/s;scale=rr*T[0]/m.G;pb=np.array([ps[0],pi[0]]);pt=np.array([pi[0],0.]);zb=np.array([0.,z[0]]);gg=[]
 for k in (0,1):
  # Integrate g z dm = integral z dp from actual p top to p base.
  g=quad(lambda u:zb[k]+scale[k]*np.log(pb[k]/(pt[k]+u*(pb[k]-pt[k]))),0,1,epsabs=1e-9,epsrel=1e-12)[0]*(pb[k]-pt[k]);gg.append(g)
 st['hydroCases']+=1;st['hydroPotentialAbsJm2']=max(st['hydroPotentialAbsJm2'],float(np.max(abs(np.asarray(gg)-G[0]))));st['hydroEnergyAbsJm2']=max(st['hydroEnergyAbsJm2'],float(abs(np.sum(E)-np.sum(A[:,:,2]))));B,*_=m.vertical(A,5000.,.08,1e-4,2e-5);work,phi,err=m.account(A,B,gamma);st['interfaceAbsJm2']=max(st['interfaceAbsJm2'],err)
# Piqueux prescribed EF geometry sanity only, not seeded seasonal model.
def mass_for_x(x,s):
 ratio=x/(gamma*(1-x));return s/(1+ratio),s*ratio/(1+ratio)
lc,li=mass_for_x(8*.043,16.);uc,ui=mass_for_x(.043,184.);A=np.array([[[lc,li,16*q70.hg(150.)],[uc,ui,184*q70.hg(150.)]]]);zz,*_=m.geometry(A,gamma);xc=m.vars(A,gamma)[-1];st['PiqueuxGeometryOnly']=dict(lowerMassFraction=.08,surfaceEF=8.,upperEF=1.,columnEF=float(xc[0]/.043),interfaceHeightM=float(zz[0]));assert zz[0]<2000 and 1<xc[0]/.043<2
assert st['horizontalCollapseRelative']<1e-12 and st['radiationCollapseWm2']<1e-10 and st['hydroPotentialAbsJm2']<1e-5 and st['interfaceAbsJm2']<1e-6
st['sourceSha']=hashlib.sha256((P/'model.py').read_bytes()).hexdigest();(P/'verification.json').write_text(json.dumps(st,indent=2,allow_nan=False));print(json.dumps(st,indent=2))
