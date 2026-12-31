"""Independent actual raw-state reconstruction for hydrostatic solid/gas column
and finite latent path; raw archive and source hashes; not physical validation."""
from pathlib import Path
import numpy as np,json,hashlib,math
from scipy.integrate import quad
from scipy.optimize import brentq
import model as x
P=x.P;m=x.m;q=x.q;G=x.G;R=x.R;CP=x.CP;TR=x.TR;gam=x.gam
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def decode(row,C):
 A=row[:8].reshape(2,4);U,M=row[8:]
 c,i,f,h=A.T;gas=c+i;mass=gas+f;n=c+gam*i
 def Lt(T,j):return gas[j]*m.q70.hg(T)+(f[j]*m.q70.hs(T) if f[j]>0 else 0.)
 T=np.array([TR+h[j]/(CP*gas[j]) if f[j]==0 else brentq(lambda t:Lt(t,j)-h[j],85.,200.,xtol=1e-11)for j in range(2)])
 Tg=TR+U/C if M==0 else brentq(lambda t:C*(t-TR)+M*m.q70.hs(t)-U,85.,200.,xtol=1e-11)
 Ps=G*mass.sum();Pi=G*mass[1];pc=np.array([Ps,Pi])*c/n
 scale=R*n*T/(G*mass);z=scale[0]*np.log(Ps/Pi)
 # Direct pressure integral of log p via q=t² regularization at p=0.
 meanLog=np.array([quad(lambda q:2*q*np.log(lo+(hi-lo)*q*q),0.,1.,epsabs=1e-11)[0]for lo,hi in ((Pi,Ps),(0.,Pi))])
 zmean=np.array([scale[0]*(np.log(Ps)-meanLog[0]),z+scale[1]*(np.log(Pi)-meanLog[1])])
 potential=G*mass*zmean;PV=R*n*T;E=h-PV+potential
 y=np.stack((c/n,gam*i/n),-1);mix=np.sum(np.where(y>0,y*np.log(np.maximum(y,1e-300)),0),axis=1)
 S=CP*gas*np.log(T)-R*n*(meanLog+mix)
 for j in range(2):
  if f[j]:S[j]+=f[j]*(CP*np.log(T[j])-R*m.q70.log_sat(T[j])-m.q70.latent(T[j])/T[j])
 S+=0 # surface separate
 fullS=float(S.sum()+C*np.log(Tg)+(M*(CP*np.log(Tg)-R*m.q70.log_sat(Tg)-m.q70.latent(Tg)/Tg) if M else 0.))
 assert np.min(A[:,:3])>=0 and M>=0 and np.all((f==0)|((T>=85)&(T<=200)))
 return dict(A=A,U=U,M=M,T=T,Tg=Tg,Ps=Ps,Pi=Pi,pc=pc,E=E,S=fullS,scale=scale,z=z,meanZ=zmean,meanLog=meanLog,book=np.r_[sum(c+f)+M,sum(i),sum(E)+U])
r=json.loads((P/'results.json').read_text());man=json.loads((P/'manifest.json').read_text());cases=r['cases'];assert r['modelSha']==sha(P/'model.py')
by={(v['case'],v['config']):v for v in cases};checks=0;worst={k:0. for k in ('pressure','partial','temperature','groundT','potential','dryGeometry','dryPressure','dryTemperature','dryEntropy','E','C','NC','entropyDecrease','phaseSolidLedger','groundSolidLedger','exactLatent','phaseScalarMass','physicalEPartition','pressureSnowLedger','settleReGuard','Q105SurfaceParity','Q105SensibleParity','holdoutCheck')}
rows_checked=0;unsupported=0;noPhase=0;meanSupProbe=0;partial_check=0
for item in man:
 path=P/item['name'];assert path.stat().st_size==item['bytes']<800000 and sha(path)==item['sha'];name=item['name'][5:-4]
 arr=np.load(path);assert set(arr.files)==set(item['arrays'])
 for k,v in item['arrays'].items():
  z=arr[k];assert list(z.shape)==v['shape'] and hashlib.sha256(z.tobytes()).hexdigest()==v['sha'];checks+=2
 for config,*_ in r['configs']:
  c=by[name,config];states=arr[config+'_states'];C=c['Csoil'];assert len(states)==c['steps']+1
  assert np.array_equal(states[0],x.vec(*x.actual(c['j'],c['i'])[:3]))
  a=decode(states[0],C);b=decode(states[-1],C);rows_checked+=2
  # Exact Q105 zero-solid hydrostatic geometry and pressure parity.
  A=a['A'][:,[0,1,3]][None];dry=m.vars(A,gam);p=m.geometry(A,gam)
  for key,val in [('dryGeometry',max(abs(a['z']-p[0][0]),np.max(abs(a['E']-p[-1][0])))),('dryPressure',max(abs(a['Ps']-dry[2][0]),abs(a['Pi']-dry[3][0]),np.max(abs(a['pc']-[dry[4][0],dry[5][0]])))),('dryTemperature',np.max(abs(a['T']-dry[1][0]))),('dryEntropy',abs(a['S']-(m.entropy_column(A,gam)[0]+m.ground_entropy(np.array([a['Tg']]),np.array([a['M']]),np.array([C]))[0])))]:
   worst[key]=max(worst[key],float(val));assert val<2e-6
  checks+=4
  if config=='off':assert np.array_equal(states,np.broadcast_to(states[0],states.shape));checks+=1
  if config.startswith('retain') and c['rawUpperMeanLog']<=0:assert np.array_equal(states,np.broadcast_to(states[0],states.shape));noPhase+=1
  if c['status']=='fail closed':
   unsupported+=1;assert c['reason'] and c['elapsedSeconds']<r['duration'];continue
  assert c['steps']==round(r['duration']/c['dt'])
  for key,val in [('pressure',max(abs(b['Ps']-c['final']['Ps']),abs(b['Pi']-c['final']['Pi']))),('partial',np.max(abs(b['pc']-c['final']['Pc']))),('temperature',np.max(abs(b['T']-c['final']['T']))),('groundT',abs(b['Tg']-c['final']['Tg'])),('potential',np.max(abs(b['E']-c['final']['E'])))]:
   worst[key]=max(worst[key],float(val));assert val<2e-6
  checks+=5
  keys=c['statKeys'];stats=arr[config+'_stats'];assert len(stats)==c['steps']
  key=lambda k:stats[:,keys.index(k)]
  bd=b['book']-a['book']
  for k,j in [('C',0),('NC',1),('E',2)]:worst[k]=max(worst[k],abs(float(bd[j])));assert abs(bd[j])<(2e-6 if j==2 else 1e-9)
  checks+=3
  # Reconstruct solid-specific ledger, not just carbon total.
  d=b['A'][:,2]-a['A'][:,2];up=key('upperDm').sum()-key('upperFall').sum();low=key('lowerDm').sum()+key('upperFall').sum()-key('groundSnow').sum();gr=key('groundSnow').sum()+key('surfaceDm').sum()
  err=max(abs(d[1]-up),abs(d[0]-low));errG=abs(b['M']-a['M']-gr)
  worst['phaseSolidLedger']=max(worst['phaseSolidLedger'],err);worst['groundSolidLedger']=max(worst['groundSolidLedger'],errG)
  assert max(err,errG)<1e-9;checks+=2
  # Atmospheric pressure reduction only from actual transfer to ground.
  pp=abs(b['Ps']-a['Ps']+G*gr);worst['pressureSnowLedger']=max(worst['pressureSnowLedger'],pp);assert pp<1e-9
  pe=max(abs(key('fallLPartition')).max(),abs(key('fallUPartition')).max());worst['physicalEPartition']=max(worst['physicalEPartition'],pe);assert pe<2e-6
  re=max(key('fallLRe').max(),key('fallURe').max());worst['settleReGuard']=max(worst['settleReGuard'],re);assert re<=.3
  checks+=3
  # Independently integrate physical potential and entropy at raw sampled temporal states.
  ix=np.unique(np.r_[0,np.linspace(1,len(states)-1,7,dtype=int),len(states)-1])
  vals=[decode(states[k],C)for k in ix];rows_checked+=len(vals)
  dS=np.diff([v['S']for v in vals]);worst['entropyDecrease']=max(worst['entropyDecrease'],max(0.,-float(dS.min())));assert dS.min()>-2e-7
  for v,k in zip(vals,ix):
   err=v['book']-a['book'];assert abs(err[0])<1e-9 and abs(err[1])<1e-10 and abs(err[2])<2e-6
   if config.startswith('retain') and c['rawUpperMeanLog']>0:
    # Entire change is upper local phase, so finite exact latent law independently.
    T0=a['T'][1];T1=v['T'][1];sig=a['A'][1,:3].sum();f1=v['A'][1,2]
    dl=f1*m.q70.latent(T1)-a['A'][1,2]*m.q70.latent(T0);err=abs(CP*sig*(T1-T0)-dl)
    worst['exactLatent']=max(worst['exactLatent'],err);assert err<1e-6
    assert a['Ps']==v['Ps'] or abs(a['Ps']-v['Ps'])<1e-10
    assert abs(a['Pi']-v['Pi'])<1e-10 and v['pc'][1]<=a['pc'][1]+1e-9
    checks+=3
   checks+=3
  # Independent scalar inversion of phase-equilibrium target on actual initial mean-sup states.
  if config=='retain_fast' and c['rawUpperMeanLog']>0:
   c0,i0,f,h=a['A'][1];sigma=c0+i0
   def err(dm):
    gas=sigma-dm;T=brentq(lambda t:gas*m.q70.hg(t)+dm*m.q70.hs(t)-h,85.,200.)
    return np.log(a['Pi']*(c0-dm)/(c0-dm+gam*i0))-1-m.q70.log_sat(T)
   cap=(sigma*m.q70.hg(200)-h)/m.q70.latent(200)
   eq=brentq(err,0,min(cap,c0)*(1-1e-12),xtol=1e-12);dm=eq*(-np.expm1(-c['dt']/c['tau']))
   got=states[1,6];delta=abs(got-dm);worst['phaseScalarMass']=max(worst['phaseScalarMass'],delta);assert delta<1e-9;meanSupProbe+=1
  # Q105 exact branch parity if no atmospheric solid and surface-only compatible.
  if config=='couple_retain' and c['rawUpperMeanLog']<=0:
   u0=np.array([a['U']]);m0=np.array([a['M']]);C0=np.array([C]);u,A2,M2,*_=m.donor_phase(u0,A,m0,C0,gam)
   u3,A3,*_=m.finite_sensible(u,A2,M2,C0,c['dt'],gam)
   z=states[1];B=z[:8].reshape(2,4)
   dev=max(abs(z[8]-u3[0]),abs(z[9]-M2[0]),np.max(abs(B[:,[0,1,3]]-A3[0])))
   worst['Q105SurfaceParity']=max(worst['Q105SurfaceParity'],dev);assert dev==0.
# Additional independent reversal: closed heat drawn from ACTUAL warm ground of
# N85 retained state to its upper gas/ice, conditional thermal perturbation
# only (not real direct ground-to-upper conductance). Heat finite positive and
# no crossing; compare finite sublimation + exact H/T response.
rev=[];name='N85peak';c=by[name,'retain_fast'];C=c['Csoil'];row=np.load(P/f'case-{name}.npz')['retain_fast_states'][-1];A=row[:8].reshape(2,4).copy();U,M=row[8:];a=decode(row,C)
for heat in (1e3,1e4,5e4):
 B=A.copy();B[1,3]+=heat;u=U-heat;b=decode(x.vec(B,u,M),C);assert b['Tg']>=b['T'][1] and b['S']>=a['S']-1e-7
 E0=b['book'];F,info=x.phase(B,u,M,C,1,600.,600.);f=decode(x.vec(F,u,M),C)
 assert info['dm']<0 and f['S']>b['S'] and np.max(abs(f['book']-E0))<1e-6
 rev.append(dict(heatFromGroundJm2=heat,beforeIce=float(B[1,2]),afterIce=float(F[1,2]),sublimated=-info['dm'],temperatureBefore=b['T'].tolist(),temperatureAfter=f['T'].tolist(),groundT=b['Tg'],exactLatent=info['latentExact'],heatTransferEntropy=b['S']-a['S'],phaseEntropy=f['S']-b['S'],ledger=(f['book']-a['book']).tolist()))
 checks+=4
# Independent primary simplified slip (Stevens2025 eq24) comparison; not fitted.
dragcmp=[]
for group,name,j,i in r['selection']:
 A,U,M,C=x.actual(j,i);z=x.geom(A);T=z['t'][1];P0=z['p'][1]
 for radius in (10e-6,32e-6,64e-6):
  if T<100 or T>200:continue
  try:d=x.fall_rate(A,1,radius)
  except ValueError:continue
  mu=x.viscosity(T);lam=mu/P0*np.sqrt(np.pi*R*T/2)
  simple=2*1600*G*radius**2/(9*mu)*(1+lam/radius)
  dragcmp.append([float(d['v']/simple),float(d['v']),float(d['Re'])])
# Standalone actual two-leg settling oracle: derive mass via independently
# evaluated terminal rate and compare exact physical E partition from pressure
# quadrature before/after each leg (no stage summary dependence).
legchecks=[]
for group,name,j,i in r['selection']:
 if by[name,'retain_fast']['rawUpperMeanLog']<=0:continue
 A,U,M,C=x.actual(j,i);A,pa=x.phase(A,U,M,C,1,120.,600.)
 for radius in (10e-6,32e-6):
  B=A.copy();v=U;f=M
  for k in (1,0):
   aa=decode(x.vec(B,v,f),C);sig=B[k,:3].sum();temp=aa['T'][k];pressure=aa['Pi'] if k==1 else aa['Ps'];mu=x.viscosity(temp)
   rho=pressure/(R*temp);meanfree=mu/pressure*np.sqrt(np.pi*R*temp/2);kn=meanfree/radius
   speed=2*G*(1600-rho)*radius**2/(9*mu)*(1+kn*(1.246+.42*np.exp(-.87/kn)))
   rate=speed*pressure/(G*aa['scale'][k]*sig)
   desired=B[k,2]*(-np.expm1(-rate*120))
   oldE=aa['E'].copy();oldU=v
   B1,v1,f1,ds=x.settle(B,v,f,C,k,120.,radius);bb=decode(x.vec(B1,v1,f1),C)
   packet=ds['fell']*(m.q70.hs(temp)+G*aa['meanZ'][k])
   expected=np.array([packet,-packet]) if k==1 else np.array([-packet,0.])
   pe=max(np.max(abs(bb['E']-oldE-expected)),abs(v1-oldU-(packet if k==0 else 0.)))
   err=abs(desired-ds['fell'])
   if ds['supportLimited']:assert 0<=ds['fell']<=desired+1e-12
   else:assert err<1e-10
   assert pe<2e-6 and np.max(abs(bb['book']-aa['book']))<2e-6 and bb['S']>=aa['S']-1e-7
   legchecks.append(dict(case=name,r=radius,leg=k,desired=desired,accepted=ds['fell'],supportLimited=ds['supportLimited'],massError=err,partitionError=pe,entropy=bb['S']-aa['S']))
   B,v,f=B1,v1,f1;checks+=4
# Independent central derivative on mixed surface phase line at most actual
# suspended-cloud initial states; pressure-log integration independent of model.
aff=[]
for group,name,j,i in r['selection']:
 A,U,M,C=x.actual(j,i)
 if by[name,'retain_fast']['rawUpperMeanLog']<=0 or M<1e-3:continue
 A,pa=x.phase(A,U,M,C,1,120.,600.);aa=decode(x.vec(A,U,M),C);hd=m.q70.hg(aa['Tg'])
 e=1e-5
 def s_at(d):
  B=A.copy();B[0,0]-=d;B[0,3]-=d*hd;return decode(x.vec(B,U+d*hd,M+d),C)['S']
 fd=(s_at(e)-s_at(-e))/(2*e);ana=x.ground_affinity(A,aa['Tg'],hd);aff.append(abs(fd-ana));assert abs(fd-ana)<1e-3;checks+=1
out=dict(checks=checks,rawStatesIndependent=rows_checked,completedCases=len(cases)-unsupported,unsupportedCases=unsupported,baseOnlyOrNoSupIdentityCases=noPhase,positiveUpperScalarRootChecks=meanSupProbe,max=worst,finiteReverseHeatTests=rev,independentSettlingLegs=dict(cases=len(legchecks),massErrorMax=max(a['massError']for a in legchecks),partitionErrorMax=max(a['partitionError']for a in legchecks),entropyMin=min(a['entropy']for a in legchecks),supportLimited=sum(a['supportLimited']for a in legchecks)),mixedGroundAffinityFiniteDifference=dict(cases=len(aff),max= max(aff)),dragComparison=dict(samples=len(dragcmp),ratioRange=[min(x[0]for x in dragcmp),max(x[0]for x in dragcmp)],speedRange=[min(x[1]for x in dragcmp),max(x[1]for x in dragcmp)],maxRe=max(x[2]for x in dragcmp)),modelSha=sha(P/'model.py'),manifestSha=sha(P/'manifest.json'))
(P/'qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
