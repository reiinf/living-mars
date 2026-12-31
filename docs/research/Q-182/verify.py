"""Independent actual source, gas opening, Q176 phase, conserved column/packet,
pressure work and signed surface evolution verification."""
from model import *
C=0
def check(b):
 global C;C+=np.size(b)
 if not np.all(b):raise AssertionError(('check',C,np.asarray(b).shape))
def close(a,b,rtol=1e-10,atol=1e-9):check(np.isclose(a,b,rtol=rtol,atol=atol))
def B(Q,S,y,x,z,xyz,r):
 q=Q[0];s=S[0];d,w,U=y;mass=q[:,0].sum()+s[0]+d+w
 # Exact Q108 lower/upper interface pressure products cancel in total E.
 J=x['rf']*mass+r*np.cross(xyz,q[:,1:4].sum(axis=0))[2]+s[3]
 return np.array([np.sum(q[:,0]-q[:,5],dtype=np.longdouble)+d,np.sum(q[:,5],dtype=np.longdouble)+s[0]+w,np.sum(q[:,4],dtype=np.longdouble)+s[1]+s[2]+U+x['fixed']+G*z*mass,J],np.longdouble)
def verify(c):
 f=P/(c['label']+'.npz');check(sha(f)==c['archiveSHA']);a=np.load(f);x=c['opening'];sf=D/'Q-170'/f"{x['source']}.npz";check(sha(sf)==x['archiveSHA']);orig=np.load(sf);j=x['cell'];z=float(a['z'][0]);xyz=a['xyz'][0];r=math.sqrt(float(orig['poreRF2'][j])/sum(xyz[:2]**2))
 close(a['A'],orig['A'][j]);close(z,orig['z'][j]);close(xyz,orig['xyz'][j]);close(a['oldQ'][0],orig['qFinal'][j]);close(a['oldS'][0],orig['sFinal'][j]);close(a['oldTd'][0],orig['tdFinal'][j]);close(x['originalW'],orig['poreW'][j,0]);close(x['oldH'],orig['HFinal'][j,0]);close(x['V'],orig['poreCapacityVolume'][j,0]);close(x['poreK'],orig['poreConductance'][j,0]);close(x['path'],.5*orig['poreOverlap'][j,0]);close(x['fraction'],x['V']/(.5*orig['poreOverlap'][j,0]))
 Q,S,TD,y=[a[k]for k in ('q','s','td','y')];origQ=a['oldQ'];origS=a['oldS'];oldrow=origQ[0,0];d,w,H=x['gasDebit'];mass=d+w;u=oldrow[1:4]/oldrow[0]
 close(origQ[0,0,:6]-Q[0,0,:6],np.r_[mass,mass*u,H,w],atol=1e-6);close(S[0,3]-origS[0,3],r*np.cross(xyz,mass*u)[2],atol=1e-6);close(y[:2],[d,x['originalW']+w]);close(y[2]+x['fixed'],x['oldH']+H,atol=1e-8)
 B0=B(Q,S,y,x,z,xyz,r);bookOrig=B(origQ,origS,np.array([0.,x['originalW'],x['oldH']-x['fixed']]),x,z,xyz,r);close(B0,bookOrig,rtol=2e-13)
 Y=a['steps_y'];QQ=a['steps_q'];SS=a['steps_s'];TT=a['steps_td'];PF=a['steps_phase'];preQ=a['steps_preQ'];preS=a['steps_preS'];raw=a['steps_raw'];hh=a['history'];records=a['records']
 check(np.isfinite(hh));check(len(hh)==len(records)==c['steps']);close(c['acceptedSeconds'],records[:,0].sum())
 toa=np.longdouble(0.);net=0.
 for k in range(len(hh)):
  h=hh[k];heat,dm,md,ev,ed,pos,neg,dt=h[2:10];check(dt>0);close(dt,records[k,0]);close(md,dm*RV/R,atol=1e-14);close(pos-neg,dm,atol=1e-14);check(min(pos,neg)>=0)
  # Independent state delta of actual receiver; q8 projected phase may change,
  # but dry/water/energy/momentum stocks must not change in projection.
  dr=raw[k]-preQ[k];close(dr[0,0,[0,4,5,6]],[dm-md,ev-ed,dm,dm],rtol=1e-7,atol=1e-6)
  close(raw[k][:,:,:6],QQ[k][:,:,:6],atol=1e-8);close(Y[k]-y,[md,-dm,heat-ev+ed],rtol=1e-8,atol=2e-7);close(SS[k][0,1]-preS[k][0,1],-heat,atol=2e-7);close(SS[k][0,3]-preS[k][0,3],-r*np.cross(xyz,dr[0,:,1:4].sum(axis=0))[2],atol=.01);close(SS[k][0,[0,2]],preS[k][0,[0,2]]);close(TT[k]@orig['Cdeep'],SS[k][:,2],atol=2e-7)
  pp=v.phase(*Y[k],x['V']);close(PF[k],pp,rtol=3e-9,atol=1e-8);check(pp[4]>0 and pp[5]>0 and pp[6]/sum(pp[5:])<=.02)
  # Inherited pressure work product split independent of Q114.account.
  _,aa=atm.geometry(preQ[k],np.array([z]),p);_,bb=atm.geometry(QQ[k],np.array([z]),p);wP=.5*(aa['Pi']+bb['Pi'])*(bb['h']-aa['h']);phi=.5*(aa['h']+bb['h'])*(bb['Pi']-aa['Pi']);close(wP,a['steps_pressureWork'][k]);close(phi,a['steps_pressurePhi'][k]);close(bb['Pi']*bb['h']-aa['Pi']*aa['h'],wP+phi,atol=2e-6)
  toa+=np.longdouble(h[1]);b=B(QQ[k],SS[k],Y[k],x,z,xyz,r);res=b-B0;res[2]-=toa
  close(res[:2],0,atol=5e-9);check(abs(res[2])<.001);check(abs(res[3])<.2)
  # Actual ground settling/vapor bookkeeping before pore exchange.
  close(preS[k][0,0]-S[0,0],h[22]-h[23]+h[24],atol=1e-10)
  if c['law']!='sealed':check(h[21]<=.1)
  else:close([dm,md,ev,ed,pos,neg],0)
  # Replay independent original Q164 physics at endpoints: no invented heat.
  if k in (0,len(hh)-1):
   mesh=SimpleNamespace(n=1,area=a['A'],xyz=a['xyz'],radius=r)
   arg=dict(m=mesh,z=a['z'],K=orig['K'][j:j+1],Cdeep=orig['Cdeep'],mode='night' if 'night' in x['source'] else 'day')
   nq,ns,nt,st,stage=q164.step(Q,S,TD,arg,records[k].tolist(),True);close(nq,preQ[k],atol=1e-8);close(ns,preS[k],atol=1e-8);close(nt,TT[k],atol=1e-9);close(st['toa']/a['A'][0],h[1],atol=1e-7)
  Q,S,TD,y=QQ[k],SS[k],TT[k],Y[k];net+=dm
 close(net,c['netPoreVapourKgM2'],atol=1e-12)
 if c['law']=='measured':check(c['steps']==0 and 'outside' in c['failure']['message'])
 if c['failure']:check(c['failure']['inputUnchanged'])
 print(c['label'],c['steps'],c['failure'])
r=json.load(open(P/'results.json'));check(r['modelSHA']==sha(P/'model.py'))
for c in r['cases']:verify(c)
(P/'verification.json').write_text(json.dumps(dict(assertions=C,pass_=True),indent=2)+'\n');print('PASS',C)
