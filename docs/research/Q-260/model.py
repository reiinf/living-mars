"""Archive boundary audit, actual finite Q214/Q132 law and reduced replay."""
from pathlib import Path
import math,json,sys,importlib.util,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,rel):
 s=importlib.util.spec_from_file_location(name,D/rel);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
e=load('q260_q214','Q-214/experiment.py');m=e.m;old=e.q182;g=e.g;p=e.p;rad=m.q164;CS=old.CS;G=old.G
# Native warm surface extension Q219 only for prescribed-boundary sensitivity,
# native radiation trajectory keeps strict Q182 exactly.
w=load('q260_q219','Q-219/model.py');q=load('q260_q218','Q-218/model.py')
SOL=88775.
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def frames():
 refs,none,records,micros,scopes,hashes=e.chain();out={}
 for label,seq in [('deep',refs),('none',none)]:
  data=[]
  for a,ref in zip(seq,refs):
   for j in range(len(ref['records'])):
    state=[a['steps_'+k][j].copy()for k in e.KEYS]
    # Source stage stored deep and no-source, not entire radiation split.
    it=len(data);scope=scopes[it]
    data.append(dict(state=state,preS=a['steps_preS'][j].copy(),preTD=a['steps_preTd'][j].copy(),sourceF=a['steps_F'][j].copy(),
     toa=float(a['history'][j][1 if scope==188 else 2]),rec=records[it],micro=float(micros[it]),scope=scope,
     ext=float(a['steps_ext'][j,0])if 'steps_ext'in a else None))
  out[label]=data
 for label in ('shallow','middle'):
  data=[]
  for i in range(4):
   f=D/'Q-214'/f'{label}-{i:02}.npz';z=np.load(f)
   for j in range(len(z['history'])):
    data.append(dict(state=[z[k][j].copy()for k in e.KEYS],preS=z['preS'][j].copy(),preTD=z['preTD'][j].copy(),sourceF=z['F'][j].copy(),toa=float(z['history'][j,1]),rec=z['record'][j],micro=float(z['micro'][j]),scope=int(z['scope'][j]),
     saved={k:z[k][j].copy()for k in ('radLayer','radSens','radASR','radOLR','radGround','groundFall','groundEvap','groundDep','flux','poreHeat')}))
  out[label]=data
 return out,hashes
def boundary(Q,S,x,rec):
 # Same exact finite atmospheric mix/fall and actual Q132 optical law as
 # Q164. Actual input, not replayed temperature or a fitted sink.
 dt=rec[0];z=x['z'];mesh=x['m'];c=rad.coupled
 qm,*_=c.vertical_mix(Q,z,mesh,dt,1000.,rad.OMEGA,p);qf,*_=c.vertical_fall(qm,z,mesh,dt,3e-6,rad.OMEGA,True,p)
 qr,sr,led,fr=rad.batch.BATCH(qf,S,z,mesh,rec,rad.OMEGA,True,p)
 return qr,fr
def parts(state,x,src):
 Q,S,TD,y,T=state;z=float(x['z'][0]);M=Q[:,:,0];ma=Q[:,:,5]
 # Q108.geometry E_layer = q[4]+G z s +/- moving Pi*h. Sum cancels
 # pressure product; hence exact air total from archived q8, no reproject.
 airH=float(np.sum(Q[:,:,4],dtype=np.longdouble));airGeo=float(G*z*np.sum(M,dtype=np.longdouble));surfGeo=G*z*float(S[0,0]);pvGeo=G*z*float(y[0]+y[1])
 # independent kinetic term, enthalpy subtract; not separate physical radiation reservoir.
 kinetic=float(.5*np.sum(Q[:,:,1:4]**2/M[:,:,None]));source=float(np.asarray(T)@np.asarray(src['cap']))if len(T) else 0.
 return np.array([source,float(S[0,2]),float(S[0,1]),float(y[2]),airH-kinetic,kinetic,airGeo+surfGeo+pvGeo],float)
def prep(case,source,x0,rows):
 # reconstruct each actual finite boundary term and exact thermal stage, use
 # Q214 source-before-radiation native order. Ground exchange energy recovered
 # from actual surface after conductive + pore operations, not a guessed sink.
 ix,state,src=e.opening(x0)
 if case=='none':
  src=src.copy();src['cap']=np.zeros(0);src['T']=np.zeros(0);src['n']=0;src['connect']=src['internal']=0.;state[-1]=np.zeros(0)
 initial=parts(state,ix,src);prev=state;out=[];maxer=0.;t=0.
 for j,r in enumerate(rows):
  Q0,S0,TD0,y0,T0=prev;Q,S,TD,y,T=r['state'];dt=float(r['rec'][0]);t+=dt
  qr,fr=boundary(Q0,r['preS'],ix,r['rec'])
  asr=float(fr['ASR'][0]);olr=float(fr['OLR'][0]);toa=asr-olr;H=float(fr['sensible'][0]);ext=float(fr['surfaceHeat'][0]+fr['conductive'][0])
  err=abs(toa-r['toa']);maxer=max(maxer,err);assert err<2e-6
  if r.get('ext')is not None:assert abs(ext-r['ext'])<2e-6
  if 'saved'in r:
   z=r['saved'];assert np.max(abs(fr['layerHeat']-z['radLayer']))<2e-6 and abs(H-float(z['radSens'][0]))<2e-6 and abs(asr-float(z['radASR'][0]))<2e-6 and abs(olr-float(z['radOLR'][0]))<2e-6 and abs(float(fr['surfaceHeat'][0])-float(z['radGround'][0]))<2e-6
  # Native diffusion exact solve, separate archived material h; source stage
  # used solely as verified actual input. Recover actual ground exchange via
  # native finite ground law, giving independently measured E_ground.
  Hn,tn,flux,ts,_=m.diffuse(float(S0[0,1]+ext),float(S0[0,0]),r['preTD'][0],ix['Cdeep'],ix['K'][0],dt,'mineral')
  assert max(abs(tn-TD[0]))<2e-8
  if 'saved'in r:assert np.max(abs(flux-r['saved']['flux'][0]))<2e-6
  sn=S0.copy();sn[0,1]=Hn;sn[0,2]=m.h(tn,'mineral')@ix['Cdeep']
  qn,sg,lg,fg=rad.coupled.ground_exchange(qr,sn,ix['z'],ix['m'],dt,3e-7,3e-6,True,rad.OMEGA,p)
  # Q182 sealed pore no mass exchange; pressure re-projection only; surface
  # after ground exchange differs from archive by sealed heat exactly.
  pe=float(y[2]-y0[2]);gh=float(sg[0,1]-Hn);dw=float(sg[0,0]-S0[0,0])
  assert abs(float(sg[0,1])-float(S[0,1])-pe)<3e-6 and abs(float(sg[0,0])-float(S[0,0]))<1e-12
  assert abs(float(sg[0,2])-float(S[0,2]))<2e-5
  if 'saved'in r:
   z=r['saved'];assert abs(pe-float(z['poreHeat']))<1e-6
   for k,v in [('groundFall',fg['ice_settled']),('groundEvap',fg['evaporated']),('groundDep',fg['deposited'])]:assert abs(float(z[k])-float(v[0]))<1e-12
  # Total atmospheric + surface geo ledger; radiation directly evaluated.
  # Native ground mass exchange accompanying heat is separate from thermal flux.
  E=parts(r['state'],ix,src);delta=E-parts(prev,ix,src);res=float(sum(delta)-toa)
  assert abs(res)<3e-5
  # Eair+geo, cumulative ledger and independent surface identity.
  assert abs(float(delta[2])+float(flux[0])+pe-ext-gh)<3e-6
  out.append([t,dt,r['micro'],r['scope'],toa,asr,olr,H,ext,gh,dw,float(flux[0]),pe,float(-delta[0]),*E,*delta,float(sum(delta)-toa),float(S[0,0]),float(old.ground.surface_decode(S,p,CS,old.CD)[0][0]),float(old.phase(y,ix['V'])[0]),float(np.sum(Q[:,:,5])),
   float(fr['layerHeat'][0,0]),float(fr['layerHeat'][0,1]),float(fr['surfaceHeat'][0]),float(fr['conductive'][0])])
  prev=r['state']
 return np.asarray(out),initial,maxer,ix,state,src
KEYS=['t','dt','micro','scope','TOA','ASR','OLR','sensible','surfaceExt','groundH','groundW','soilFlux','poreHeat','sourceOut',
 'source','dry','surface','pore','airNoKE','airKE','geo','dsource','ddry','dsurface','dpore','dairNoKE','dairKE','dgeo','res','surfaceW','surfaceT','poreT','airW','radLower','radUpper','radGround','oldConductive']
