"""Independent checkpoint/flux/phase/ledger audit and matched differential
climate/thermal response, plus analytic half-space diffusion check."""
from model import *
from scipy.special import erfc,erfcinv
C=0
def check(b):
 global C;C+=np.size(b)
 if not np.all(b):raise AssertionError(('check',C,np.asarray(b).shape))
def close(a,b,rtol=1e-10,atol=1e-8):check(np.isclose(a,b,rtol=rtol,atol=atol))
def book(Q,S,y,T,src,x):
 q0=Q[0];s=S[0];d,w,U=y;mass=q0[:,0].sum()+s[0]+d+w;z=float(x['z'][0]);m=x['m'];j=x['rf']*mass+m.radius*np.cross(m.xyz[0],q0[:,1:4].sum(axis=0))[2]+s[3]
 E=np.sum(q0[:,4],dtype=np.longdouble)+s[1]+s[2]+U+x['fixed']+q182.G*z*mass+np.sum(np.array(src['cap'],np.longdouble)*T.astype(np.longdouble),dtype=np.longdouble)
 return np.array([np.sum(q0[:,0]-q0[:,5],dtype=np.longdouble)+d,np.sum(q0[:,5],dtype=np.longdouble)+s[0]+w,E,j],np.longdouble)
def verify(c):
 f=P/(c['label']+'.npz');check(sha(f)==c['archiveSHA']);a=np.load(f);src=c['source'];parent=D/'Q-188'/f"{c['parent']}.npz";check(sha(parent)==c['parentSHA']);old=np.load(parent);isStart=c['shallow']or c.get('pathControl',False)
 orig=lambda k:old[k] if isStart else old['steps_'+k][-1]
 for k in ('Q','S','TD','y','T'):check(np.array_equal(a[k],orig(k)))
 x,*_=opening(c['parent'],isStart);check(x['archiveSHA']==c['sourceSHA']);close(src['cap'],old['cap']);close(a['cap'],old['cap']);close(a['A'],old['A']);close(a['xyz'],old['xyz']);close(a['z'],old['z']);close(a['Cdeep'],old['Cdeep']);close(a['K'],old['K']);close(c['initialSourceJ'],float(a['A'][0]*(a['T']@a['cap'])))
 n=src['n'];idx=src['index'];check(idx==0 if c['shallow']else idx==len(a['Cdeep'])-1);g0=RESULTS[c['parent']]['source']
 for k in ('connect','internal','volume','rho','cp','dT','area','depth','Tref','sourceExcessJ'):close(src[k],g0[k])
 Q,S,TD,y,T=[a[k]for k in ('Q','S','TD','y','T')];B0=book(Q,S,y,T,src,x);hh=a['history'];records=a['records'];check(len(hh)==len(records)==c['nSteps']);check(np.isfinite(hh));close(records[:,0].sum(),c['acceptedSeconds']);toa=np.longdouble(0.);net=np.longdouble(0.)
 for i,h in enumerate(hh):
  Qn,Sn,TDn,yn,Tn,F,ps,ptd,phase=(a['steps_'+k][i]for k in ('Q','S','TD','y','T','F','preS','preTd','pore'));dt=records[i,0]
  if n:
   cvec=np.r_[a['Cdeep'][idx],a['cap']];prev=np.r_[TD[0,idx],T];new=np.r_[ptd[0,idx],Tn];K=np.r_[src['connect'],np.full(n-1,src['internal'])]
   close(F,dt*K*np.diff(new),rtol=2e-10,atol=1e-7);close(cvec*(new-prev),np.r_[F[0],F[1:]-F[:-1],-F[-1]],atol=2e-6);check(np.min(new)>=np.min(prev)-1e-8 and np.max(new)<=np.max(prev)+1e-8);close(float(a['cap']@(T-Tn)),h[3],atol=2e-6)
  else:check(len(F)==0 and h[3]==0 and np.array_equal(ps,S) and np.array_equal(ptd,TD))
  close(ps[0,2]-S[0,2],h[3],atol=2e-6);check(np.array_equal(ps[:,[0,1,3]],S[:,[0,1,3]]));ix=np.arange(TD.shape[1])!=idx;check(np.array_equal(ptd[:,ix],TD[:,ix]));close(Sn[0,2],TDn[0]@a['Cdeep'],atol=2e-6)
  close(phase,q182.v.phase(*yn,x['V']),rtol=3e-9,atol=1e-8);close(yn[:2],y[:2],atol=1e-12)
  toa+=np.longdouble(h[2]);net+=np.longdouble(h[3]);b=book(Qn,Sn,yn,Tn,src,x);res=b-B0;res[2]-=toa
  close(res[:2],0,atol=1e-8);check(abs(res[2])<.01 and abs(res[3])<.2);close(h[4],float(net),atol=1e-6)
  close(h[24],a['steps_radSens'][i].sum());close(h[25],a['steps_radLayer'][i].sum());close(h[26],-a['steps_radGroundMass'][i].sum());close(h[2],a['steps_radASR'][i].sum()-a['steps_radOLR'][i].sum(),atol=1e-7)
  if i in (0,len(hh)-1):
   qq,ss,tt,yy,st=q182.step(Q,ps,ptd,y,x,records[i].tolist(),'sealed',min(c['micro'],dt));close(qq,Qn,atol=1e-8);close(ss,Sn,atol=1e-8);close(tt,TDn,atol=1e-9);close(yy,yn,atol=1e-9)
  Q,S,TD,y,T=Qn,Sn,TDn,yn,Tn
 close(net,c['sourceNetJm2'],atol=1e-7);close(float(a['cap']@(a['T']-T))*float(a['A'][0]),c['sourceNetJ'],rtol=1e-10,atol=.01)
 if c['failure']:check(c['failure']['inputUnchanged'])
 print(c['label'],len(hh),c['failure'],flush=True)
rows={}
for f in sorted(P.glob('results-*.json')):
 r=json.load(open(f));check(r['modelSHA']==sha(P/'model.py'))
 for c in r['cases']:rows[c['label']]=c
check(len(rows)==6)
for c in rows.values():verify(c)
# Disconnected identity claims only if original Q188 no-source and isolated
# state equal at terminal, and exact native isolated replay in continuation.
x,Q,S,TD,y,T,src,meta=opening('isolated');a=np.load(P/'none.npz');check(all(np.array_equal(a[k],o)for k,o in [('Q',Q),('S',S),('TD',TD),('y',y)]));check(src['connect']==0)
for i in [0,len(a['records'])-1]:
 Q,S,TD,y=[a[k]if i==0 else a['steps_'+k][i-1]for k in ('Q','S','TD','y')]
 v0=step(Q,S,TD,y,T,src,x,a['records'][i].tolist(),min(rows['none']['micro'],a['records'][i,0]));check(all(np.array_equal(z,a['steps_'+k][i])for k,z in zip(('Q','S','TD','y'),v0[:4])));check(np.array_equal(v0[4],T));close(v0[-1]['sourceFlux'],0)
# Analytic half-space check: real conditional TES diffusivity; finite-difference
# homogeneous independent ideal boundary step (not actual slab/atmosphere).
def diffusivity_control(c):
 est=c['diffusionEstimate'];alpha=est['alpha'];z=est['depth'];dt=60.;dx=.005;length=2.;n=round(length/dx)+1;u=np.zeros(n);u[0]=1.;fo=alpha*dt/dx**2;check(fo<.5)
 targets=sorted([(max(1,round(est['t10_s']/dt)),.1),(max(1,round(est['t50_s']/dt)),.5)])
 samples=[]
 for i in range(1,targets[-1][0]+1):
  u[1:-1]+=fo*(u[:-2]-2*u[1:-1]+u[2:]);u[-1]+=2*fo*(u[-2]-u[-1])
  for nstep,_ in targets:
   if i==nstep:
    t=i*dt;pred=float(erfc(z/(2*math.sqrt(alpha*t))));calc=float(np.interp(z,np.arange(n)*dx,u));check(abs(pred-calc)<.003);samples.append(dict(time=t,analytic=pred,numeric=calc,absError=abs(pred-calc)))
 return dict(depth=z,alpha=alpha,t10_s=est['t10_s'],t50_s=est['t50_s'],samples=samples)
# Compare same chronological accepted timestamp, decompose actual column
# energies, plus differential changes relative to each continuation opening.
def comps(name,ref):
 a=np.load(P/(name+'.npz'));b=np.load(P/(ref+'.npz'));ta=a['history'][:,0];tb=b['history'][:,0];common=sorted(set(ta)&set(tb));check(len(common)>0);t=common[-1];i=list(ta).index(t);j=list(tb).index(t)
 def extract(v,k):
  init=np.r_[v['Q'][0,:,4].sum(),v['S'][0,1],v['S'][0,2],v['y'][2]]
  end=np.r_[v['steps_Q'][k,0,:,4].sum(),v['steps_S'][k,0,1],v['steps_S'][k,0,2],v['steps_y'][k,2]]
  h=v['history'][:k+1]
  return dict(init=init,end=end,toa=h[:,2].sum(),source=h[:,3].sum(),sen=h[:,24].sum(),rad=h[:,25].sum(),mass=h[:,26].sum(),soil=h[-1,6],pore=h[-1,8],waterair=h[-1,20],watersurface=h[-1,21])
 p,r=extract(a,i),extract(b,j);d=(p['end']-p['init'])-(r['end']-r['init']);expect=p['source']-r['source']+p['toa']-r['toa'];close(d.sum(),expect,atol=.002)
 return dict(test=name,reference=ref,commonSeconds=float(t),energyChangeDifferenceJm2=d.tolist(),sourceDeliveryDifferenceJm2=p['source']-r['source'],toaDifferenceJm2=p['toa']-r['toa'],sensibleDifferenceJm2=p['sen']-r['sen'],atmosphereRadDifferenceJm2=p['rad']-r['rad'],groundMassEnergyDifferenceJm2=p['mass']-r['mass'],surfaceTdiff=p['soil']-r['soil'],poreTdiff=p['pore']-r['pore'],airWdiff=p['waterair']-r['waterair'],surfaceWdiff=p['watersurface']-r['watersurface'])
comp=[comps('small','none'),comps('high','none'),comps('high_refined','high'),comps('shallow_small','deep_path')]
control=dict(isolated=dict(parentSHA=meta['parentSHA'],sourceExcessJ=src['sourceExcessJ'],remainingRelativeJ=float((T-src['Tref'])@src['cap'])*float(x['m'].area[0]),netToSoilJ=0.,exactSharedTrajectory='none.npz',acceptedSeconds=rows['none']['acceptedSeconds'],nativeReplays=2),analytic=[diffusivity_control(rows['deep_path']),diffusivity_control(rows['shallow_small'])],matched=comp)
(P/'controls.json').write_text(json.dumps(control,indent=2,allow_nan=False)+'\n');(P/'verification.json').write_text(json.dumps(dict(assertions=C,pass_=True),indent=2)+'\n');print('PASS',C,flush=True)
