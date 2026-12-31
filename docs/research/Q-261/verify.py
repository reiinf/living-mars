"""Independent local finite-volume flux replay and thermodynamic balances."""
from model import *
import json,hashlib
from collections import defaultdict
N=0;worst=defaultdict(float);minDS=math.inf;minHK=math.inf;minDiff=math.inf
def ck(ok,label):
 global N;N+=1
 if not ok:raise AssertionError(label)
def near(a,b,t,label):
 er=abs(float(a)-float(b));worst[label]=max(worst[label],er);ck(er<=t,(label,a,b,er,t))
def sh(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def eos(g,S,nv,nd,x,vol):
 T,P0,c,xb,pvb,Vb,vb,ib,db,ice,U,entropy,W,d,wf,df=map(float,S)
 near(T, T,0,'finite T');ck(LO<=T<TM-.02 and 50<=P0<=50000 and min(nv)>=0 and min(nd)>=0 and max(x)<=.25,'phase domain');near(P0,c*RU*T,1e-8,'common P');near(pvb,xb*P0,1e-8,'bulk partial P');near(vb*RV*T/Vb,pvb,1e-8,'bulk vapor EOS');near(db*R*T/Vb,P0-pvb,1e-7,'bulk dry EOS');near((nd.sum()*MD),df,1e-14,'film dry');near((nv.sum()*MW),wf,1e-14,'film water');near(W,g['w'],1e-14,'water stock declaration');near(d,g['d'],1e-14,'dry stock declaration');near(wf+vb+ib+ice,W,1e-13,'closed water');near(df+db,d,1e-13,'closed dry');near(Vb+vol.sum()+(ib+ice)/RI,g['V0'],2e-13,'closed geometry');near(U,g['U'],3e-5,'closed energy')
 for vv,dd,xx,V in zip(nv,nd,x,vol):near((vv+dd)*RU*T/V,P0,1e-7,'cell common P');near(vv/(vv+dd),xx,1e-13,'cell mole fraction')
 u=g['C']*T+d*(CP-R)*T+(wf+vb)*(old.hv(T)-RV*T)+(ib+ice)*(old.hc(T,'ice')-PR/RI);near(U,u,2e-5,'energy EOS')
 def sd(pd):return CP*math.log(T/TM)-R*math.log(pd/PR)
 def sv(pv):return m.CPV*math.log(T/TM)-RV*math.log(pv/PR)
 sc=sv(math.exp(old.logi(T)))-(old.hv(T)-old.hc(T,'ice'))/T
 ss=g['C']*math.log(T/TM)+(ib+ice)*sc+db*sd(P0-pvb)+(vb*sv(pvb)if vb else 0.)
 for vv,dd,xx in zip(nv,nd,x):ss+=dd*MD*sd(P0*(1-xx))+(vv*MW*sv(P0*xx)if vv else 0.)
 near(entropy,ss,3e-8,'entropy EOS');peq=math.exp(old.logi(T)+(P0-PR)/(RI*RV*T))
 if ib>0:near(pvb,peq,1e-8,'bulk ice saturation')
 else:ck(pvb<=peq+1e-8,'bulk not supersaturated')

def qs(path,B,sys):
 # Independent Q255 same frozen path with the optional stagnant carrier
 # Kn term in the integrated logarithm. Not a source of transient flux.
 T,P0,xb=B[0],B[1],B[3];xe=math.exp(old.logi(T)+(P0-PR)/(RI*RV*T))/P0;gap=max(0.,xe-xb-2e-13*max(xe,xb));alpha=sys['alpha']
 if gap==0 or alpha==0:return 0.
 D12=(1.654e-5*101300 if sys['binary']=='wallace'else 1.387e-5*100000)*(T/273.15)**1.5/P0;DK=2/3*path['r']*math.sqrt(8*RV*T/math.pi);beta=D12/DK if sys['kn']else 0.;K=alpha*path['Ai']*P0/math.sqrt(2*math.pi*RV*T);G=path['A']/path['L']*D12*P0/(RU*T)*MW
 left,right=0.,1.
 for _ in range(60):
  eta=(left+right)/2;high=xe-eta*gap;fg=G*math.log1p((1-eta)*gap/(1-high+beta));hk=K*eta*gap
  if hk>fg:right=eta
  else:left=eta
 return K*(left+right)/2*gap

def main():
 global minDS,minHK,minDiff
 r=json.loads((P/'results.json').read_text());source=json.loads((D/'Q-255/results.json').read_text());ck(r['sourceQ255SHA']==sh(D/'Q-255/results.json'),'source hash');rs={z['name']:z for z in source['runs']};runs={z['name']:z for z in r['runs']}
 for name,z in runs.items():
  g=z['system'];paths=g['paths'];vol=np.concatenate([np.full(p['N'],p['A']*p['L']/p['N'])for p in paths]);orig=rs['reopen-axial'if name.startswith('warm')else 'cold-axial']['startB'];origf=rs['reopen-axial'if name.startswith('warm')else 'cold-axial']['f0'];near(g['d'],orig['d'],1e-15,'escrow dry');near(g['w'],orig['w']+origf,1e-14,'escrow water');near(g['U'],orig['U'],1e-7,'escrow energy');near(g['V0'],orig['V']+origf/RI,2e-13,'escrow volume');near(g['C'],orig['C'],1e-10,'escrow heat capacity');ck(vol.sum()<orig['Vg']*.01,'film volume carved')
  S=nv=nd=x=None;sec=0.;nsteps=0;totalZ=0.;checkIndex=0
  for ff in z['files']:
   p=P/ff['name'];ck(sh(p)==ff['sha'],'archive SHA');a=np.load(p);S0,NV0,ND0,X0=a['S0'],a['NV0'],a['ND0'],a['X0'];ck(ff['end']-ff['start']==len(a['flux']),'archive length')
   if S is None:
    S,nv,nd,x=S0,NV0,ND0,X0;eos(g,S,nv,nd,x,vol);near(nv.sum()*MW,z['start']['filmWater'],1e-14,'initial carved vapor');near(nd.sum()*MD,z['start']['filmDry'],1e-14,'initial carved dry');ck(np.max(np.abs(nv-np.array(z['initialNv'])))<1e-20,'initial exact film');ck(np.max(np.abs(nd-np.array(z['initialNd'])))<1e-20,'initial exact dry')
    if name!='cold-redistributed-vapor':near(S[0],orig['T'],1e-7,'initial T');near(S[1],orig['P'],1e-6,'initial P');near(S[3],orig['xv'],1e-12,'initial bulk composition')
   else:ck(np.array_equal(S,S0)and np.array_equal(nv,NV0)and np.array_equal(nd,ND0)and np.array_equal(x,X0),'chunk continuity')
   for jj,(row,S1,nv1,nd1,x1,pr,F,vf,df) in enumerate(zip(a['flux'],a['state'],a['nv'],a['nd'],a['x'],a['path'],a['F'],a['vf'],a['df'])):
    dt,ds,nit,vr,dr=row;sec+=dt;nsteps+=1;ck(dt>=5*max(p['L']for p in paths)/180.-1e-14,'acoustic guard');eos(g,S1,nv1,nd1,x1,vol);near(S1[11]-S[11],ds,2e-8,'step entropy');minDS=min(minDS,ds);ck(ds>=-2e-8,'closed entropy');off=0;Zsum=0.;bulkV=0.;maxVr=maxDr=0.
    for pp,rec in zip(paths,pr):
     n=pp['N'];sl=slice(off,off+n);off+=n;zv,xs,res,D12,DK,De,g0,xe,Tg,Pg,cg,xbg=rec;Zsum+=zv;V=pp['A']*pp['L']/n;dx=pp['L']/n;nx=nv1[sl]/(cg*V);F0=F[sl];vf0=vf[sl];df0=df[sl];near(Pg,cg*RU*Tg,1e-7,'iterate pressure');near(Tg,S1[0],1e-9+1e-12,'finite T iteration');near(Pg,S1[1],1e-6+1e-9,'finite P iteration');near(cg,S1[2],1e-10+1e-12,'finite c iteration');near(xbg,S1[3],1e-11+1e-13,'finite xB iteration')
     Dref=(1.654e-5*101300 if g['binary']=='wallace'else 1.387e-5*100000)*(Tg/273.15)**1.5/Pg;Dk=2/3*pp['r']*math.sqrt(8*RV*Tg/math.pi);de=Dref/(1+Dref/Dk)if g['kn']else Dref;near(D12,Dref,1e-18,'binary D');near(DK,Dk,1e-15,'Knudsen D');near(De,de,1e-18,'film D');gg=De*cg*pp['A']/dx*dt;near(g0,2*gg,1e-18,'left half cell')
     # Independent reconstruction of total-mole displacement and Fick/
     # upwind water flux, including right half-cell and boundary dry zero.
     exF=zv-np.arange(1,n+1)*V*(cg-S[2]);near(np.max(np.abs(F0-exF)),0.,1e-19,'total molar displacement');speed=max(abs(zv),float(np.max(np.abs(F0))))/(dt*cg*pp['A']);Kn=9e-6*(Tg/200)*(600/Pg)/pp['r'];Ma=speed/180;Re=cg*MD*speed*2*pp['r']/m.mu_co2(Tg);head=8*m.mu_co2(Tg)*pp['L']*speed/(pp['r']**2*Pg)if pp['L']>=20*pp['r']else 0.;ck(Kn<=.01 and Ma<=.1 and Re<=1000 and head<=.01,'independent film regime guard')
     for i in range(n):
      xn=nx[i+1]if i+1<n else xbg;dif=(gg if i+1<n else 2*gg)*(nx[i]-xn);v=dif+F0[i]*(nx[i]if F0[i]>=0 else xn);near(df0[i],dif,1e-19,'film diff flux');near(vf0[i],v,1e-19,'film vapor flux')
      if 0<nx[i]<1 and 0<xn<1:
       sd=RU*dif*math.log(nx[i]*(1-xn)/(xn*(1-nx[i])));minDiff=min(minDiff,sd);ck(sd>=-1e-18,'separate diffusion entropy')
     exs=(zv+g0*nx[0])/(zv+g0)if zv>=0 else nx[0]+zv*(1-nx[0])/g0;near(xs,exs,1e-12,'surface x');xe0=math.exp(old.logi(Tg)+(Pg-PR)/(RI*RV*Tg))/Pg;near(xe,xe0,1e-13,'surface saturation');K=g['alpha']*pp['Ai']*Pg/math.sqrt(2*math.pi*RV*Tg)/MW;delta=xe-xs;rate=K*math.copysign(max(0.,abs(delta)-2e-13*max(abs(xs),xe)),delta);near(zv-dt*rate,res,max(1e-19,dt*K*2e-14),'HK residual replay');ck(abs(res)<=max(1e-19,2e-8*abs(zv),dt*K*2e-14) or abs(S1[9])<1e-16 or abs(g['capacity']-S1[9])<1e-16,'HK implicit or finite cap')
     if xs>0 and xe>0:
      si=RU*zv*math.log(xe/xs);minHK=min(minHK,si);ck(si>=-1e-18,'separate interface entropy')
     dry=F0-vf0;dv=np.r_[zv,vf0[:-1]]-vf0;dd=np.r_[0.,dry[:-1]]-dry;maxVr=max(maxVr,float(np.max(np.abs(nv1[sl]-nv[sl]-dv))));maxDr=max(maxDr,float(np.max(np.abs(nd1[sl]-nd[sl]-dd))));bulkV+=vf0[-1]*MW
    near(vr,maxVr,1e-19,'local vapor record');near(dr,maxDr,1e-19,'local dry record');ck(maxVr<=1e-16 and maxDr<=1e-16,'local finite balances');near(S1[9],S[9]-Zsum*MW,1e-16,'wall finite mass');near((S1[6]+S1[7])-(S[6]+S[7]),bulkV,1e-14,'bulk finite delivery');totalZ+=Zsum*MW
    if checkIndex<len(z['checkpoints']) and abs(sec-z['checkpoints'][checkIndex]['t'])<1e-8:
     c=z['checkpoints'][checkIndex];near(c['frost'],S1[9],1e-16,'checkpoint frost');near(c['filmWater'],S1[14],1e-14,'checkpoint film inventory');near(c['interfaceRate'],Zsum*MW/dt,1e-18,'checkpoint interface flux');near(c['bulkDeliveryRate'],bulkV/dt,1e-18,'checkpoint delivery flux');steady=sum(qs(p,S1,g)for p in paths)if S0[9] and g['alpha']else 0.;near(c['quasiSteadyTotal'],steady,max(1e-18,2e-8*steady),'steady comparator independently solved');checkIndex+=1
    S,nv,nd,x=S1,nv1,nd1,x1
  near(sec,z['accepted'],1e-7,'elapsed');near(totalZ,z['netFrost'],1e-14,'gross interface finite mass');near(S[9],z['end']['frost'],1e-16,'final frost');ck(nsteps==z['steps'],'step count');ck(checkIndex==len(z['checkpoints']),'checkpoint count')
 for name in ('cold-empty','cold-seeded','warm-inaccessible'):
  z=runs[name];near(z['netFrost'],0.,1e-15,'equilibrium or inaccessible no interface exchange');ck(z['accepted']==z['targets'][-1],'control complete')
 for name in ('warm-axial','warm-axial-refined','warm-axial-coarsegrid','warm-lateral-only'):
  z=runs[name];ck(z['accepted']==z['targets'][-1],'transient horizon complete');c=z['checkpoints'][-1];ck(abs(c['bulkDeliveryRate']-c['quasiSteadyTotal'])<.03*c['quasiSteadyTotal'],'long film approaches conditional steady')
 a,b=runs['warm-axial'],runs['warm-axial-refined'];ck(abs(a['netFrost']-b['netFrost'])<.02*b['netFrost'],'long transient refinement');ck(runs['cold-redistributed-vapor']['netFrost']<=0,'finite supersaturated film deposits')
 # Compare finite startup and late rates only within supported, frozen
 # geometry; no assertion of a real geological clock.
 lateral={round(x['t'],6):x for x in runs['warm-lateral-only']['checkpoints']};ck(lateral[.002]['bulkDeliveryRate']<.01*lateral[.002]['quasiSteadyTotal'],'early finite axial lag');ck(.5*lateral[1.]['quasiSteadyTotal']<lateral[1.]['bulkDeliveryRate']<.8*lateral[1.]['quasiSteadyTotal'],'one-second axial transient');ck(abs(lateral[6.]['bulkDeliveryRate']-lateral[6.]['quasiSteadyTotal'])<.01*lateral[6.]['quasiSteadyTotal'],'late axial conditional steady')
 a,b=runs['warm-axial'],runs['warm-axial-refined'];c0=next(x for x in a['checkpoints']if x['t']==.002);ck(c0['interfaceRate']>c0['bulkDeliveryRate'] and c0['filmWater']>a['start']['filmWater'],'early finite film storage')
 for dur in (600.,3600.):
  oldcase=next(x for x in source['finiteRelease']if x['geometry']=='axial'and x['dt']==dur);target=oldcase['record']['released'];aa=next(x for x in a['checkpoints']if x['t']==dur);bb=next(x for x in b['checkpoints']if x['t']==dur);lossA=a['start']['frost']-aa['frost'];lossB=b['start']['frost']-bb['frost'];ck(abs(lossA-lossB)<.01*lossB and abs(lossB-target)<.01*target,'finite transient vs frozen Q255 long control')
 ck(len(r['applicability']['cases'])==len(runs),'applicability report cases');ck(len(r['applicability']['atomicRefusals'])==2 and all(x['failure']for x in r['applicability']['atomicRefusals']),'atomic unsupported controls');ck(all(z['maxKn']<=.01 and z['maxMachConservative']<=.1 and z['maxReConservative']<=1000 and z['maxPoiseuilleHeadRatio']<=.01 and z['minAcousticCrossings']>=5-1e-10 for z in r['applicability']['cases']),'applicability report passes');
 result=dict(passAll=True,checks=N,cases=len(runs),minStageDS=minDS,minInterfaceChemicalEntropy=minHK,minDiffusionChemicalEntropy=minDiff,maxResiduals=dict(worst));(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',N,result)
if __name__=='__main__':main()
