"""Independent actual input, size moment, phase and transfer ledgers, Q155 mono parity."""
from pathlib import Path
import math,json,numpy as np
import model as m
P=m.P;D=m.D;J=json.load(open(P/'results.json'));Q=m.Q;p=Q.p;S=np.load(D/'Q-155/states.npz');R=json.load(open(D/'Q-155/results.json'));checks=0;worst={}
def ck(v,name):
 global checks
 checks+=np.size(v);assert np.all(v),name
def err(k,v):worst[k]=max(worst.get(k,0.),float(np.max(abs(v))) if np.size(v) else 0.)
for src,h in J['sourceSHA'].items():ck(m.sha(D/src)==h,'pinned source')
for pack in J['packs']:ck(m.sha(P/pack['path'])==pack['sha'] and (P/pack['path']).stat().st_size==pack['bytes']<800000,'archive proof')
# Q144 official local cache must match the earlier authorized primary-source preparation hashes.
C=m.optical_module();R144=json.load(open(D/'Q-144/results.json'))
for src,h in R144['dataHashes'].items():ck(m.sha(C.CACHE/src)==h,'pinned official local source cache')
# Independent core-free ideal lognormal moment comparison, only numerical quadrature control.
for variance in [.1,.2]:
 x,w=np.polynomial.hermite.hermgauss(9);w/=sum(w);f=np.exp(np.sqrt(2*np.log1p(variance))*x);M=lambda k:float(w@f**k)
 ref=M(5)/M(3)**(5/3);ck(abs(ref-(1+variance)**5)<1e-4,'ideal Stokes mass moment check');err('analyticMoment',ref-(1+variance)**5)
mesh,zs,*_=Q.q114.q101.inputs()
for c in J['cases']:
 name=c['name'];key=c['key'];A=np.load(P/(name+'.npz'));q=A[key+'_q'];s=A[key+'_s'];I=A[key+'_I'];N=A[key+'_N'];U=A[key+'_U'];Ng=A[key+'_Ng'];H=A[key+'_hist'];F=A[key+'_flow'];n=c['actualCohorts'];j=c['cell'];z=zs[j];x=mesh.xyz[j]
 for fld,a in [('opening',q[0]),('groundOpening',s[0])]:ck(np.array_equal(a,S[name+'_'+fld]),'actual Q155 exact q/s')
 ck(abs(N[0].sum(axis=1)-S[name+'_NOpening'])<1e-6,'finite actual initial N');ck(np.array_equal(U[0],S[name+'_UOpening']),'finite actual initial unused');ck(np.all(Ng[0]==0),'zero new ground count');ck(abs(I[0].sum(axis=1)-(q[0,:,5]-q[0,:,6]-q[0,:,7]))<1e-15,'finite exact initial ice');ck(np.all(np.isfinite(I)),'finite');ck(I>=0,'nonnegative ice');ck(N>=0,'nonnegative N');ck(U>=0,'unused N positive');ck(Ng>=0,'ground N positive');ck(np.all((I==0)|(N>0)),'positive mass needs nuclei');ck(abs(I.sum(axis=2)-(q[:,:,5]-q[:,:,6]-q[:,:,7]))<1e-12,'whole q8 phase stock')
 # Independent coated-radius and effective variance definitions, lognormal analytic limits.
 d=m.r0**3+np.divide(I,4*math.pi/3*917*N,out=np.zeros_like(I),where=N>0);r=np.where(N>0,d**(1/3),0.)
 for ii in range(len(H)):
  for l in range(2):
   mask=(I[ii,l]>0)&(N[ii,l]>0);rr=r[ii,l,mask];nn=N[ii,l,mask];hist=H[ii,5+l*5:10+l*5]
   if len(rr):
    m2=sum(nn*rr**2);m3=sum(nn*rr**3);m4=sum(nn*rr**4);mom=np.array([m3/m2,m4*m2/m3**2-1,min(rr),max(rr),sum(nn*rr)/sum(nn)]);ck(abs(mom-hist)<1e-12,'independent PSD moments')
    if c['accepted']>0:
     for radius in rr:
      drag=m.Q155.drag(float(H[ii,1+l]),float(H[ii,3+l]),float(radius));ck(drag['Re']<=10 and drag['Mach']<=.01 and drag['KnD']<=1,'strict each bin drag support')
   else:ck(hist==0,'zero moments no ice')
 if c['variance']>0:
  nodes,weights=np.polynomial.hermite.hermgauss(c['bins']);weights=weights/math.sqrt(math.pi);f=np.exp(math.sqrt(2*math.log1p(c['variance']))*nodes);mantleweights=weights*f**3/sum(weights*f**3)
  for l in range(2):
   if I[0,l].sum()>0:
    ck(abs(N[0,l,l*c['bins']:(l+1)*c['bins']]/N[0,l].sum()-weights)<1e-14,'independent GH number weights');ck(abs(I[0,l,l*c['bins']:(l+1)*c['bins']]/I[0,l].sum()-mantleweights)<1e-14,'independent GH mantle weights');ck(H[0,6+l*5]>=-1e-12 and H[0,6+l*5]<=c['variance']+1e-6,'finite quadrature/core width bounded by target');
    if c['variance']<=.2:ck(abs(H[0,6+l*5]-c['variance'])<.02,'narrow conditional width resolution')
 # Whole finite conservation and independent phase/number transfer bookkeeping.
 water=q[:,:,5].sum(axis=1)+s[:,0];D0=q[:,:,0]-q[:,:,5];energy=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]);Jax=mesh.radius*np.sum(np.cross(x,q[:,:,1:4])[:,:,2],axis=1)+Q.q114.OMEGA*mesh.radius**2*np.sum(x[:2]**2)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3];Ntotal=N.sum(axis=(1,2))+U.sum(axis=1)+Ng.sum(axis=1)+c['initialNg'];ck(abs(water-water[0])<1e-9,'finite water');ck(abs(energy-energy[0])<1e-5,'finite energy');ck(abs(D0.sum(axis=1)-D0[0].sum())<1e-8,'finite dry');ck(abs(Jax-Jax[0])<.02,'finite angular');ck(abs(Ntotal-Ntotal[0])<1e-4,'finite counted nuclei');err('waterKgM2',water-water[0]);err('energyJm2',energy-energy[0]);err('dryKgM2',D0.sum(axis=1)-D0[0].sum());err('axialAbs',Jax-Jax[0]);err('countM2',Ntotal-Ntotal[0]);T=H[:,1:3];u=q[:,:,1:4]/q[:,:,0,None];Hq=q[:,:,4]-.5*q[:,:,0]*np.sum(u*u,axis=2);HH=p.cp*D0*T+q[:,:,6]*Q.micro.th.phase_enthalpy(T,'vapour',p)+I.sum(axis=2)*Q.micro.th.phase_enthalpy(T,'ice',p);ck(abs(Hq-HH)<2e-6,'independent Q45 energy');err('enthalpy',Hq-HH)
 ck(H[-1,0]==c['accepted'],'accepted time');ck(abs(Ng[-1].sum()-c['groundNAdded'])<1e-8,'ground count result')
 if len(F):
  di=F[:,1:1+4*n].reshape(-1,2,2,n).sum(axis=1);release=F[:,1+4*n:1+8*n].reshape(-1,2,2,n).sum(axis=1);fall=F[:,1+8*n:1+10*n].reshape(-1,2,n);fn=F[:,1+10*n:1+12*n].reshape(-1,2,n);vel=F[:,1+12*n:1+14*n].reshape(-1,2,n);re=F[:,1+14*n:1+16*n].reshape(-1,2,n)
  incoming=np.stack((fall[:,1]-fall[:,0],-fall[:,1]),axis=1);ni=np.stack((fn[:,1]-fn[:,0],-fn[:,1]),axis=1);ck(abs(np.diff(I,axis=0)-di-incoming)<1e-11,'bin ice ledger');ck(abs(np.diff(N,axis=0)+release-ni)<1e-5,'bin active N/release ledger');ck(abs(np.diff(U,axis=0)-release.sum(axis=2))<1e-5,'unspent/released N');ck(abs(np.diff(Ng,axis=0)-fn[:,0])<1e-5,'ground N per cohort');ck(abs(np.diff(s[:,0])-fall[:,0].sum(axis=1)-F[:,-2])<1e-12,'ground water');ck((fall>=0)&(fn>=0),'positive packet');ck((vel>=0)&(re<=10),'strict velocity/Re');err('phaseBinKgM2',np.diff(I,axis=0)-di-incoming);err('countBinM2',np.diff(N,axis=0)+release-ni)
  ck(abs(fall[:,0].sum()-c['settleKgM2'])<1e-14 and abs(fall[:,1].sum()-c['fallKgM2'])<1e-14,'reported deposition/fall');ck(abs(np.maximum(-F[:,1:1+4*n],0).sum()-c['phaseSublimated'])<1e-14,'reported sublimation')
  if not c['fall']:ck(fall==0,'no-fall matched')
 # Every optical result fully supported or entire layer is explicit reject, not hiding large bins.
 for ii,suffix in [(0,'op0'),(-1,'op1')]:
  O=A[key+'_'+suffix]
  for l in range(2):
   mask=(I[ii,l]>0)&(N[ii,l]>0);support=160<=T[ii,l]<=270 and np.all((r[ii,l,mask]*1e6>=.8)&(r[ii,l,mask]*1e6<=100));
   if not len(r[ii,l,mask]):ck(O[l]==0,'exact clear')
   elif not support:ck(O[l]==-1,'strict whole distribution optical reject')
   else:ck(O[l,:,0]>=O[l,:,1],'passive extinction');ck(O[l,:,1]>=0,'positive scattering');ck(abs(O[l,:,2])<=O[l,:,1],'bounded angular moment')
   if support and len(r[ii,l,mask]) and name=='heldfast' and c['variance'] in (0.,.1) and c['bins']<=5 and c['dt']==50 and c['fall']:
    C=m.optical_module();pieces=[]
    for rr,nn in zip(r[ii,l,mask],N[ii,l,mask]):
     sw,b,tail=C.properties(float(T[ii,l]),float(rr*1e6));pieces.append(nn*math.pi*rr*rr*np.vstack((sw,b,tail)))
    test=np.add.reduce(pieces);ck(abs(test-O[l])<2e-10,'independent per-bin optical sum');err('opticalTau',test-O[l])
 # Exact mono Q155 same local step benchmark.
 if c['variance']==0:
  old=next(v for v in R['cases'] if v['name']==name and v['law']=='loth' and v['fall'] and v['dt']==50);base=S[old['key']+'_q'];ck(q.shape==base.shape,'matched mono accepted steps');ck(abs(q-base)<1e-6,'mono Q155 state parity');ck(abs(s-S[old['key']+'_s'])<1e-7,'mono ground parity');err('monoQ',q-base);err('monoS',s-S[old['key']+'_s'])
(P/'verification.json').write_text(json.dumps(dict(status='PASS',checks=int(checks),maxResidual=worst),indent=2)+'\n');print(checks,worst)
