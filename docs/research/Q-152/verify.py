"""Independent native Q26/scalar Darcy, Q80 replay, sampled Q134 full-stage audit.
No import of Q152 model/step/trap, no new water or use of archived outcomes as input to first/last replay."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,math,subprocess
from scipy.integrate import quad
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
sys.path.insert(0,str(D/'Q-134'));q134=load('q152v_q134','Q-134/model.py');sys.path.pop(0)
q122=q134.q122;q116=q122.q116;base=q134.base;q114=q134.q114;atm=q134.atm;q80=q122.q86.q80;G=q134.G;OMEGA=q134.OMEGA
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
dig=lambda q,s:hashlib.sha256(q.tobytes()+s.tobytes()).hexdigest()
count=0
def check(c):
 global count
 count+=np.size(c);assert np.all(c)
def near(a,b,rtol=0.,atol=0.):
 a,b=np.asarray(a),np.asarray(b);check(np.abs(a-b)<=atol+rtol*np.abs(b))
def read(meta):
 f=P/meta['file'];check(f.stat().st_size==meta['bytes']);check(f.stat().st_size<800000);check(sha(f)==meta['sha256']);return np.load(f,allow_pickle=False)
p=subprocess.Popen(['node',str(P/'native.mjs')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
def replay(x):
 p.stdin.write(json.dumps(x,allow_nan=False)+'\n');p.stdin.flush();r=json.loads(p.stdout.readline());assert r['ok'];return r['out']
def front_check(inp,o):
 d=o['dm'];W=inp['water'];P0=inp['pore'];a=inp['area'];b=inp['pond'];theta=.25;rho=1000.;z0=P0/(rho*a*theta);z1=o['front'];k=inp['k'];Pc=inp['Pc'];dt=inp['dt'];P=inp['pressure']
 check(d>=0.);check(d<=W+1e-8);check(z1>=z0-1e-12);check(z1<=.1+1e-12);near(o['pore'],P0+d,atol=1e-8);near(o['pore'],rho*a*theta*z1,atol=1e-7)
 gate=o['gate']
 if gate is not None:
  vapor=611.657*math.exp((2.5/.0004615)*(1/273.16-1/inp['T']));check(gate['supported']==(P>=vapor and P-Pc>=vapor))
  if not gate['supported']:check(d==0.)
 if inp['mode']=='sealed':
  check(d==0.);v=o['staticLimitKg']/rho;check(v>=0.);check(v<=min(W/rho,a*theta*(.1-z0))+1e-9)
  if v>0 and gate['supported']:
   z=z0+v/(a*theta);v0=a*theta*(.1-z0);head=(W/rho-v)/b;res=Pc+rho*G*(head+z)-P*v/(v0-v)
   if v<min(W/rho,v0)-1e-8:near(res,0.,atol=1e-5)
  return
 if inp['mode']=='off':check(d==0.)
 if d>0:
  alpha=Pc+rho*G*(W/(rho*b)+(a*theta/b)*z0);beta=rho*G*(1-a*theta/b);mob=k/(o['viscosity']*theta)
  elapsed=quad(lambda z:z/(alpha+beta*z)/mob,z0,z1,epsabs=1e-9,epsrel=1e-10)[0]
  check(elapsed<=dt+1e-6);near(d,rho*a*theta*(z1-z0),atol=1e-7)
  if d<W-1e-7 and z1<.1-1e-10:near(elapsed,dt,atol=1e-6)
def main():
 data=json.load(open(P/'results.json'));check(sha(P/'model.py')==data['modelSHA']);check(sha(P/'native.mjs')==data['nativeSHA']);check(sha(D/'Q-26/solver/infiltration.mjs')==data['Q26SHA']);check(sha(D/'Q-26/solver/fluid.mjs')==data['Q26FluidSHA'])
 for r in data['heldoutQ116']:
  f=D/'Q-116'/(r['source']+'.npz');a=np.load(f);check(sha(f)==r['sourceSha']);check(replay(r['inputs'])==r['outputs']);check(r['trapKg']>0.);near(r['trapKg'],float(a['remainingSurfaceL'].sum()),atol=1e-7);check(replay(r['tensionInputs'])==r['tensionOutputs']);check(r['tensionTrapKg']==0.)
  for inp,o in zip(r['tensionInputs'],r['tensionOutputs']):front_check(inp,o);check(o['reason']=='capillary-tension/cavitation-unresolved')
  for i,inp,o in zip(np.ndindex(a['A'].shape),r['inputs'],r['outputs']):
   near(inp['water'],a['remainingSurfaceL'][i]);near(inp['T'],a['Tf'][i]);front_check(inp,o)
 rows={r['label']:r for r in data['cases']};metrics={}
 for r in rows.values():
  cfg=r['config'];dt=cfg['dt'];source=D/'Q-149'/(r['source']+'-opening.npz');check(sha(source)==r['sourceSha']);old=np.load(source);a0=read(r['archives'][0]);fp=q116.footprint(r['site'],shift=(2,-2)if r['site']=='hellas'else(0,0));m=fp['m'];j=fp['parent'];A=fp['A'];Z=fp['z'];C=old['C'];z=old['parentZ'];bg=1-A.sum()/m.area[j];rf2=m.radius**2*np.sum(q122.fineXYZ(fp)[...,:2]**2,axis=-1);x=dict(fp=fp,m=m,z=z,C=C,bg=bg);check(a0['A']==A);check(a0['z']==Z);check(C==a0['C'])
  for k in ('T0','I0','L0','extra0'):
   if k=='extra0':check(a0[k]==old['openingExtra'])
   else:check(a0[k]==old[k])
  q0,s0,T,I,L=[old[k].copy()for k in('q0','s0','T0','I0','L0')];e,jg=a0['extra0'];B0=base.book(q0,s0,z,m,T,I,L,C,fp,OMEGA,e,jg);W0=(I+L).sum(dtype=np.longdouble);tag,pore,front,pH,pTag=[np.zeros_like(A)for _ in range(5)];terrain=0.;fall=ev=dep=tagEv=gross=0.;maxrel=0.;maxE=0.;previous=dig(q0,s0);stageReplay=0
  for n,s in enumerate(r['series']):
   a=read(r['archives'][n+1]);check(s['qInSHA']==previous);previous=s['qOutSHA']
   check(a['contact_T0']==T);check(a['contact_I0']==I);check(a['contact_L0']==L);check(a['tag0']==tag)
   dm=a['contact_dm'];rt=a['tagEvap'];near(rt,np.maximum(dm,0.)*np.divide(tag,I+L,out=np.zeros_like(tag),where=I+L>0),atol=1e-10)
   newTag=tag-rt+a['fall'];near(newTag,a['pore_tagBefore'],atol=1e-10);near((a['IBeforePore']+a['LBeforePore']-I-L),a['fall']-dm,atol=1e-8)
   # Full actual Q134 sampled stage recomputation from original untouched
   # predecessor first/last archive (last global hashes also check).
   if n==0 or n==r['accepted']-1:
    q,surf=(q0,s0)if n==0 else(a['globalQ0'],a['globalS0']);check(dig(q,surf)==s['qInSHA'])
    qq,ss,tt,ii,ll,_,_,rr,aa=q134.step(q,surf,T,I,L,x,dt,True,True,1000.,3e-7,3e-6,OMEGA,e,jg,True,True,True)
    check(dig(qq,ss)==s['qOutSHA']);near(tt,a['TBeforePore'],atol=0.);near(ii,a['IBeforePore'],atol=0.);near(ll,a['LBeforePore'],atol=0.);near(aa['fine_fineDepositKg'],a['fall'],atol=0.)
    if n==r['accepted']-1:check(qq==a['globalQ1']);check(ss==a['globalS1'])
    stageReplay+=1
   # Actual parent pressure from lower+upper weight. Actual Q26 inputs equal
   # archived finite donor and front, no extra mass. Native unmodified replay.
   tr=s['trap'];pressure=G*a['parentQAfter'][:,0].sum();near(pressure,tr['pressure'],atol=1e-8);check(replay(tr['inputs'])==tr['outputs'])
   for i,inp,o in zip(np.ndindex(A.shape),tr['inputs'],tr['outputs']):
    near(inp['water'],a['LBeforePore'][i]);near(inp['pore'],pore[i]);near(inp['T'],a['TBeforePore'][i]);near(inp['pressure'],pressure,atol=1e-8);near(inp['area'],A[i]*cfg['fraction']);near(inp['pond'],A[i]);front_check(inp,o)
   check(a['pore_poreBefore']==pore);check(a['pore_frontBefore']==front);check(a['pore_poreHBefore']==pH);check(a['pore_poreTagBefore']==pTag)
   w=a['pore_dm'];pn=a['pore_poreAfter'];fn=a['pore_frontAfter'];pHn=a['pore_poreHAfter'];pTn=a['pore_poreTagAfter'];Ta,Ia,La=[a[k]for k in('pore_T0','pore_I0','pore_L0')]
   Tb,Ib,Lb=[a[k]for k in('pore_T1','pore_I1','pore_L1')];near(w,np.array([o['dm']for o in tr['outputs']]).reshape(A.shape));near(pn-pore,w,atol=1e-8);check(w>=0.);check(w<=La+1e-8)
   near(pn,A*cfg['fraction']*.25*1000*fn,atol=1e-7);check(fn<=.1+1e-12);check(pn<=A*cfg['fraction']*.25*.1*1000+1e-7)
   # Pure liquid enthalpy and hydro debit, fixed bed datum, capillary signed
   # energy and positive dissipation; independent algebra and Q80 inverse.
   h=w*np.interp(Ta,q80.q51.TLIQ,q80.q51.HLIQ);h0=.5*G*La**2/(1000*A);h1=.5*G*(La-w)**2/(1000*A);deltaH=h0-h1;Dgrav=.5*G*(pn*fn-pore*front);Dcap=cfg['Pc']*w/1000.;dP=G*Z*w-Dgrav;diss=deltaH+Dgrav+Dcap;ex=h+dP-Dcap+diss;J=OMEGA*rf2*w
   for key,val in [('dH',h),('hydro',deltaH),('dPS',Dgrav),('dPC',Dcap),('dPE',dP),('dD',diss),('de',ex),('dj',J)]:near(a['pore_'+key],val,rtol=1e-11,atol=1e-5)
   check(diss>=-1e-9);near(pHn-pH,h,atol=4*(np.spacing(np.abs(pHn))+np.spacing(np.abs(pH)))+1e-6)
   E0=q122.solidH(Ta,Ia,La,C,A);E1=q122.solidH(Tb,Ib,Lb,C,A);maxE=max(maxE,float(np.max(abs(E1-E0-G*Z*w+ex))));near(E1-E0-G*Z*w+ex,np.zeros_like(A),atol=2.)
   for i in np.ndindex(A.shape):
    if w[i]>0:
     t,l,*_=q80.phase(float(Ia[i]+La[i]-w[i]),float(E0[i]-h[i]-deltaH[i]),float(C[i]),float(A[i]),G);near(t,Tb[i],atol=1e-10);near(l,Lb[i],atol=1e-8)
   dtag=w*np.divide(newTag,Ia+La,out=np.zeros_like(w),where=Ia+La>0);near(dtag,a['pore_dtag'],atol=1e-10);near(pTn-pTag,dtag,atol=1e-10);near(newTag-dtag,a['route_tag0'],atol=1e-10)
   src=q80.q74.Ice(0,float(fp['g'].z[0]),float(A.flat[0]),0.,1.,270.,1.)
   route=q80.ThermalRouting(fp['g'],src,Tb,C,initial_ice=Ib,initial_liquid=Lb).simulate([],0.,duration_s=dt,thermal_dt_s=dt,route_dt_s=dt,enabled=False,record=1)
   near(route['temperature'],a['route_T1'],atol=2e-10);near(route['liquid'],a['route_L1'],atol=1e-8);near(route['ice'],a['route_I1'],atol=1e-8);near(route['rows'][-1]['gross_face_water_kg'],s['route']['grossKg'],atol=1e-8);check(route['rows'][-1]['source_debit_kg']==0.)
   T,I,L,tag=[a['route_'+k]for k in('T1','I1','L1','tag1')];pore,front,pH,pTag=pn,fn,pHn,pTn
   near(tag.sum(),a['route_tag0'].sum(),atol=1e-8);check(tag>=-1e-9);check(tag<=I+L+1e-8);check(pTag<=pore+1e-8)
   fall+=float(a['fall'].sum());ev+=float(np.maximum(dm,0.).sum());dep+=float(-np.minimum(dm,0.).sum());tagEv+=float(rt.sum());gross+=s['route']['grossKg'];terrain+=s['terrainTorque']
   near((I+L+pore).sum(dtype=np.longdouble)-W0,fall-ev+dep,atol=1e-5);near(tag.sum()+pTag.sum()+tagEv,fall,atol=1e-7)
   e+=s['contact']['relativeKEtoGroundJ']+tr['energyIncrementJ']+s['route']['faceDissJ'];jg+=s['contact']['angularGroundRelative']+s['ground']['fineRemapJ']+tr['JIncrement']+s['route']['groundAngularRemap'];near([e,jg],a['extra'],rtol=5e-15,atol=1e-5)
   if n==r['accepted']-1:
    final=base.book(a['globalQ1'],a['globalS1'],z,m,T,I,L,C,fp,OMEGA,e,jg);final[1]+=pore.sum(dtype=np.longdouble);b=final-B0;b[3]-=terrain;rel=abs(b)/np.maximum(1.,abs(B0));maxrel=float(rel.max());check(rel<2e-11)
    near(final[1]+old['bank'].astype(np.longdouble).sum()+r['inactiveKg'],old['bank0'].astype(np.longdouble).sum(),atol=.25)
   if r['label']=='off':
    ref=np.load(D/'Q-149'/f'warm_mobile-step{n}.npz');check(dig(ref['q_final'],ref['s1'])==s['qOutSHA']);check(T==ref['postRouteT']);check(I==ref['postRouteI']);check(L==ref['postRouteL'])
  check(r['accepted']==cfg['steps']);check(r['failure'] is None);near([L.sum(),I.sum(),pore.sum(),ev,gross,fall,tag.sum(),pTag.sum()],[r[k]for k in('finalMobileKg','finalIceKg','finalTrappedKg','cumulativeEvapKg','cumulativeGrossKg','cumulativeFallKg','finalSurfaceTagKg','finalPoreTagKg')],atol=1e-6)
  metrics[r['label']]=dict(sampledActualQ134Replays=stageReplay,maxLocalEnergyResidualJ=maxE,finalWholeRelative=maxrel,trappedKg=float(pore.sum()),grossKg=gross)
 check(rows['fast']['finalMobileKg']<1e-6);check(rows['fast']['cumulativeGrossKg']==0.);check(rows['off']['cumulativeGrossKg']>rows['slow']['cumulativeGrossKg']>rows['mid']['cumulativeGrossKg']);check(rows['sealed']['finalTrappedKg']==0.);check(rows['sealed']['series'][0]['trap']['staticLimitKg']>0.);check(rows['cold']['finalTrappedKg']==0.);check(rows['heldout']['finalTrappedKg']>0.);check(rows['limited_contact']['finalTrappedKg']>0.);check(rows['limited_contact']['finalMobileKg']>0.);check(rows['limited_contact']['cumulativeGrossKg']>0.)
 p.stdin.close();p.wait(timeout=5)
 (P/'verification.json').write_text(json.dumps(dict(passed=True,checks=count,metrics=metrics),indent=2,allow_nan=False)+'\n');print('PASS',count)
if __name__=='__main__':main()
