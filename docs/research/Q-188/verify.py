"""Independent geometry, finite-volume heat, actual water/energy ledger,
phase and zero-source parity/replay. No use of transfer() in these audits."""
from model import *
C=0
def check(b):
 global C;C+=np.size(b)
 if not np.all(b):raise AssertionError(('check',C,np.asarray(b).shape))
def close(a,b,rtol=1e-10,atol=1e-9):check(np.isclose(a,b,rtol=rtol,atol=atol))
def book(Q,S,y,T,src,x):
 # Independent total atmosphere+ground+pore+source expression. Opposite
 # pressure-interface product cancels in total atmospheric energy.
 ar=Q[0];s=S[0];d,w,U=y;mass=ar[:,0].sum()+s[0]+d+w;z=float(x['z'][0]);m=x['m'];j=x['rf']*mass+m.radius*np.cross(m.xyz[0],ar[:,1:4].sum(axis=0))[2]+s[3]
 E=np.sum(ar[:,4],dtype=np.longdouble)+s[1]+s[2]+U+x['fixed']+q.G*z*mass+np.sum(np.array(src['cap'],np.longdouble)*T.astype(np.longdouble),dtype=np.longdouble)
 return np.array([np.sum(ar[:,0]-ar[:,5],dtype=np.longdouble)+d,np.sum(ar[:,5],dtype=np.longdouble)+s[0]+w,E,j],np.longdouble)
def verify(c):
 f=P/(c['label']+'.npz');check(sha(f)==c['archiveSHA']);a=np.load(f);src=c['source'];x,Q,S,TD,y=q.opening(c['sourceArchive'],c['cell']);check(x['archiveSHA']==c['sourceSHA']);close(Q,a['Q']);close(S,a['S']);close(TD,a['TD']);close(y,a['y']);close(x['m'].area,a['A']);close(x['z'],a['z']);close(x['m'].xyz,a['xyz']);close(x['Cdeep'],a['Cdeep']);close(x['K'],a['K']);T=a['T'];Csrc=a['cap'];close(Csrc,src['cap']);close(T,src['T']);A=float(a['A'][0]);n=src['n']
 if n:
  th=src['analogueVolume']/221e6;f=src['fraction'];z=th/n;cv=src['rho']*src['cp'];close(src['depth'],th);close(src['area'],A*f);close(src['volume'],A*f*th);close(src['sourceMassKg'],A*f*th*src['rho']);close(Csrc,np.full(n,f*z*cv));close(src['sourceExcessJ'],src['sourceMassKg']*src['cp']*src['dT']);close(src['analogueExcessJ'],src['analogueVolume']*cv*src['dT']);close(src['sourceAbsoluteJ'],A*float(T@Csrc));close(T,np.full(n,float(TD[0,-1])+src['dT']));close(src['Tref'],TD[0,-1])
  old=np.load(D/'Q-170'/f"{c['sourceArchive']}.npz");close(src['lambdaSoil'],old['lambda_'][c['cell']]);close(src['bottomDz'],old['dz'][-1]);C0=f/(.5*src['bottomDz']/src['lambdaSoil']+.5*z/src['k']) if src['connected']else 0.;close(src['connect'],C0);close(src['internal'],f*src['k']/z)
  check(0<src['area']<=221e6 and 1.1e7<=src['analogueVolume']<=2.8e7 and .037<=src['k']<=.041 and 0<=src['dT']<=1000)
 else:check(len(T)==0 and src['sourceExcessJ']==0)
 B0=book(Q,S,y,T,src,x);hh=a['history'];records=a['records'];check(len(hh)==len(records)==c['nSteps']);check(np.isfinite(hh));close(records[:,0].sum(),c['acceptedSeconds']);toa=np.longdouble(0.);net=np.longdouble(0.)
 for i,h in enumerate(hh):
  Qn,Sn,TDn,yn,Tn,F,ps,ptd,phase=(a['steps_'+k][i]for k in ('Q','S','TD','y','T','F','preS','preTd','pore'));dt=records[i,0]
  # Check all independent source interface and heat capacity terms.
  if n:
   cvec=np.r_[x['Cdeep'][-1],Csrc];old=np.r_[TD[0,-1],T];new=np.r_[ptd[0,-1],Tn];K=np.r_[src['connect'],np.full(n-1,src['internal'])]
   if src['connected']:
    close(F,dt*K*np.diff(new),rtol=2e-10,atol=1e-7);close(cvec*np.diff(np.stack([old,new]),axis=0)[0],np.r_[F[0],F[1:]-F[:-1],-F[-1]],atol=1e-6);check(np.min(new)>=np.min(old)-1e-8 and np.max(new)<=np.max(old)+1e-8)
   else:close(F,0);check(np.array_equal(new,old))
   close(float(Csrc@(T-Tn)),h[2],atol=2e-6)
  else:check(len(F)==0 and h[2]==0 and np.array_equal(ps,S) and np.array_equal(ptd,TD))
  close(ps[0,2]-S[0,2],h[2],atol=2e-6);check(np.array_equal(ps[:,[0,1,3]],S[:,[0,1,3]]));check(np.array_equal(ptd[:,:-1],TD[:,:-1]));close(Sn[0,2],TDn[0]@x['Cdeep'],atol=2e-6)
  # Native Q176 independent phase reference for same existing pore stock.
  close(phase,q.v.phase(*yn,x['V']),rtol=3e-9,atol=1e-8)
  # Native Q182 replays at first/last macro compare exact q8 and source-injected substrate state.
  if i in (0,len(hh)-1):
   qq,ss,tt,yy,st=q.step(Q,ps,ptd,y,x,records[i].tolist(),c['law'],10. if c['dt']>=1200 else 5.)
   close(qq,Qn,atol=1e-8);close(ss,Sn,atol=1e-8);close(tt,TDn,atol=1e-9);close(yy,yn,atol=1e-9);close(st['toa'],h[1],atol=1e-8)
  toa+=np.longdouble(h[1]);net+=np.longdouble(h[2]);b=book(Qn,Sn,yn,Tn,src,x);res=b-B0;res[2]-=toa
  close(res[:2],0,atol=1e-8);check(abs(res[2])<.001 and abs(res[3])<.2);close(h[3],float(net),atol=1e-6)
  Q,S,TD,y,T=Qn,Sn,TDn,yn,Tn
 close(net,c['sourceNetToSoilJm2'],atol=1e-7);close(float(net)*A,c['sourceNetToSoilJ'],atol=.01);close(float(Csrc@(a['T']-T))*A,c['sourceNetToSoilJ'],rtol=1e-10,atol=.01)
 if c['failure']:check(c['failure']['inputUnchanged'])
 print(c['label'],len(hh),c['failure'],flush=True)
rows=[]
for f in sorted(P.glob('results-*.json')):
 r=json.load(open(f));check(r['modelSHA']==sha(P/'model.py'));rows.extend(r['cases'])
check(len(rows)==7)
for c in rows:verify(c)
# Exact zero-source parity of full continuing column with original Q182 sealed;
# exact equality of isolated-source and no-source column over whole run.
a=np.load(P/'none.npz');b=np.load(P/'isolated.npz');old=np.load(D/'Q-182/sealed.npz');n=len(old['records'])
for k,l in [('Q','q'),('S','s'),('TD','td'),('y','y')]:
 check(np.array_equal(a['steps_'+k][:n],old['steps_'+l]));check(np.array_equal(a['steps_'+k],b['steps_'+k]))
check(np.array_equal(a['history'][:,1],b['history'][:,1]));check(np.array_equal(a['records'][:n],old['records']))
(P/'verification.json').write_text(json.dumps(dict(assertions=C,pass_=True,exactQ182Prefix=n,isolatedExactSteps=len(a['records'])),indent=2)+'\n');print('PASS',C)
