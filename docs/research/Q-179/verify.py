"""Independent terminal-force and actual finite domain/stock audit."""
from model import *
K=load('q179_verify173',D/'Q-173/model.py');mesh,z,*_=K.C.q101.inputs();R=json.load(open(P/'results.json'));ncheck=0;counts={};maxV=0.;maxForce=0.;maxE=0.;maxWater=0.;maxN=0.;maxOverlap=0.;maxFullMach=0.;maxCG=0.
def ck(v,name):
 global ncheck
 if not np.all(v):raise AssertionError(name)
 ncheck+=np.size(v);counts[name]=counts.get(name,0)+np.size(v)
for path,h in R['sourceSHA'].items():ck(B.sha(D/path)==h,'actual source hash')
for pck in R['packs']:
 ck(B.sha(P/pck['path'])==pck['sha'],'derived archive hash');ck((P/pck['path']).stat().st_size==pck['bytes'],'archive bytes')
def independent(T,P,r):
 # Re-space force equation instead of implemented v-space bracket.
 mu=B.vmu(T);rho=P/(B.RCO2*T);dia=2*r;Kn=mu/P*math.sqrt(math.pi*B.RCO2*T/2)/dia;C=1+Kn*(2.514+.8*math.exp(-.55/Kn));Fg=math.pi*dia**3/6*(917-rho)*B.g;fac=math.pi/8*rho*dia*dia*(mu/(rho*dia))**2
 fn=lambda Re:fac*24*Re*(1+.15*Re**.687)/C-Fg
 upper=max(1.,rho*dia*(2*B.g*(917-rho)*r*r/(9*mu))*C/mu);root=brentq(fn,0,upper,xtol=5e-324,rtol=4*np.finfo(float).eps)
 v=root*mu/(rho*dia);Ma=v/math.sqrt(B.GAMMA*B.RCO2*T);return v,root,Ma,Kn,Fg
for c in R['actualRejected']:
 d=c['drag'];v,Re,Ma,Kn,Fg=independent(c['T'],c['P'],c['r']);ck(abs(v-d['v'])<2e-13,'actual rejected root');ck(abs(Re-d['Re'])<2e-12,'actual Re');ck(abs(Ma-d['Mach'])<2e-14,'actual Ma');ck(abs(Kn-d['KnD'])<1e-14,'actual Kn')
 ck(10<Re<45 and Ma<.1 and Kn<.01,'primary new domain');ck(abs(Kn-math.sqrt(math.pi*B.GAMMA/2)*Ma/Re)<1e-14,'dimensionless identity')
 ck(abs(d['forceRelative'])<2e-13,'actual force residual');ck(d['tau']>0 and d['tau']<1,'actual terminal relaxation')
 ck(abs(c['full']['fullRelative'])<1e-5,'actual full Mach blend small');ck(abs(c['full']['cliftGauvinRelative'])<1e-4,'actual omitted continuum term small')
 ck(c['continuumTabataV'] is not None and 10<=c['continuumTabataRe']<=40,'independent continuum comparison bracket')
 try:B.drag(c['T'],c['P'],c['r'])
 except ValueError:ck(True,'legacy rejects actual')
 else:raise AssertionError('not actually rejected')
# Primary independent NS data, numerical discrepancy explicitly retained rather than calibrated.
t=np.array(R['primaryTable']);ck(np.array_equal(t[:,0],[10,15,20,25,30,40]),'primary Re range');ck(np.array_equal(t[:,1],[4.3178,3.2805,2.724,2.370,2.1218,1.7917]),'primary Table2 Cd');ck(abs(t[:,2]/t[:,1]-1-t[:,3])<1e-15,'primary comparison arithmetic');ck((t[:,3]<0)&(t[:,3]>-.05),'primary benchmark conditional error')
for c in R['cases']:
 key=c['key'];mode=c['mode'];a=np.load(P/(mode+'_'+key+'.npz'));q,s,I,N,U,Ng,h,F,call=[a[k] for k in ('q','s','I','N','U','Ng','hist','flow','calls')];source=np.load(D/'Q-161'/(c['name']+'.npz'));name=c['name'];cell=c['cell'];nb=I.shape[-1]
 ck(q[0]==source[name+'_opening'],'same actual q');ck(s[0]==source[name+'_groundOpening'],'same actual surface');ck(abs(N[0].sum(axis=1)-source[name+'_NOpening'])<1e-7,'same finite N');ck(U[0]==source[name+'_UOpening'],'same unused')
 ck(abs(I.sum(axis=2)-(q[:,:,5]-q[:,:,6]-q[:,:,7]))<1e-12,'finite ice partition');ck((I>=0)&(N>=0),'nonnegative');ck((I<=0)|(N>0),'ice needs nuclei')
 for T,Pa,r,v,Re,Ma,Kn,tau,Cd,res,new in call:
  vv,rr,mm,kk,Fg=independent(T,Pa,r);maxV=max(maxV,abs(v-vv));ck(abs(v-vv)<1e-12,'independent actual root')
  ck(abs(Re-rr)<2e-11 and abs(Ma-mm)<1e-12 and abs(Kn-kk)<1e-12,'actual dimensionless input')
  rho=Pa/(B.RCO2*T);Fd=.5*rho*v*v*math.pi*r*r*Cd;rel=abs(Fd/Fg-1);maxForce=max(maxForce,rel);ck(rel<2e-13,'actual SI force')
  if new:
   ck(Re<45 and Ma<.1 and Kn<.01 and (Re>10 or Ma>.01),'new continuum only')
   sens=full_mach_delta(dict(Mach=Ma,Re=Re,Cd=Cd));maxFullMach=max(maxFullMach,abs(sens['fullRelative']));maxCG=max(maxCG,abs(sens['cliftGauvinRelative']));ck(abs(sens['fullRelative'])<1e-4,'actual full Mach sensitivity small');ck(abs(sens['cliftGauvinRelative'])<1e-3,'actual continuum omitted term small')
  else:
   old=B.drag(T,Pa,r);maxOverlap=max(maxOverlap,abs(v-old['v']));ck(v==old['v'] and Cd==old['Cd'],'Q155 overlap exact')
  ck(tau>0,'relaxation positive')
 book=np.array([K.Q.book(a,b,z[cell],mesh.xyz[cell],mesh.radius) for a,b in zip(q,s)]);delta=book-book[0]
 if mode=='heat':delta[:,2]-=h[:,-1]
 maxE=max(maxE,float(abs(delta[:,2]).max()));maxWater=max(maxWater,float(abs(delta[:,1]).max()));ck(abs(delta[:,0])<1e-9,'dry ledger');ck(abs(delta[:,1])<1e-10,'water ledger');ck(abs(delta[:,2])<1e-5,'total energy ledger');ck(abs(delta[:,3])<.01,'axial ledger')
 count=N.sum(axis=(1,2))+U.sum(axis=1)+Ng.sum(axis=1)+c['initialNg'];maxN=max(maxN,float(abs(count-count[0]).max()));ck(abs(count-count[0])<2e-5,'nuclei conservation')
 for t,row in enumerate(F):
  di=row[1:1+2*nb].reshape(2,nb);dj=row[1+2*nb:1+4*nb].reshape(2,nb);fall=row[1+8*nb:1+10*nb].reshape(2,nb);fn=row[1+10*nb:1+12*nb].reshape(2,nb)
  want=I[t]+di+dj-fall;want[0]+=fall[1];ck(abs(want-I[t+1])<1e-12,'bin ice ledger');ck(abs(Ng[t+1]-Ng[t]-fn[0])<1e-7,'ground packet N');ck(abs(s[t+1,0]-s[t,0]-fall[0].sum()-row[-2])<1e-10,'ground finite water')
  if mode=='heat':
   f=a['flux'][t];S=a['forcing'][t,0];H=a['heat'][t];ck(abs(f[:4].sum())<1e-8 and abs(f[4:].sum()-S)<1e-8,'passive SW/LW flux book');ck(abs(H[:4].sum()-H[-2])<1e-8,'external heat book')
   per=a['per'][t];mom=a['M'][t];pi=a['preHeatI'][t];ck(abs(per.sum(axis=1)-mom)<1e-12,'all optical bins sum');ck(np.all(per[pi>0][:,:,0]>0),'all positive ice included')
 if mode=='heat' and key=='case6_dynamic_1':
  prior=np.load(D/'Q-173/case6_dynamic.npz')
  for field in ('q','s','I','N','U','Ng','hist','res','M','flux','flow'):ck(np.array_equal(a[field],prior[key+'_'+field]),'unchanged full overlap trajectory')
 if mode=='local' and key.endswith('_1'):
  prior=np.load(D/'Q-161/q126_sol_cooled_n02.npz')
  # If no new force evaluations, old prior should be bit-exact (actual prior accepted).
  if c['newCalls']==0:
   for field in ('q','s','I','N','U','Ng','hist','res','flow'):ck(np.array_equal(a[field],prior[key+'_'+field]),'unchanged local overlap trajectory')
 if c['reason']:ck(c['accepted']< (200 if mode=='heat' else 1200),'atomic prefix rejection')
# Distinct invalid hard boundaries. No arbitrary speed clipping.
for T,Pa,r in [(150,1000,1e-4),(200,10,1e-4),(200,1000,1e-9),(200,20,1e-6),(200,20000,.002),(200,20,.001),(200,20,.0005)]:
 try:d=drag(T,Pa,r)
 except (ValueError,ArithmeticError):ck(True,'unsupported hard gate')
 else:raise AssertionError((T,Pa,r,d))
out=dict(checks=int(ncheck),categories=counts,maxVelocity=maxV,maxForceRelative=maxForce,maxEnergy=maxE,maxWater=maxWater,maxNumber=maxN,maxOverlap=maxOverlap,maxFullMach=maxFullMach,maxCG=maxCG,status='PASS')
(P/'verification.json').write_text(json.dumps(out,indent=2));print(out)
