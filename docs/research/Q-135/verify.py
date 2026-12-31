"""Independent Q135 raw state, pressure integral and continuous prefix audit."""
from pathlib import Path
import sys,importlib.util, numpy as np, math,json,hashlib
from scipy.integrate import quad
from scipy.optimize import brentq
import model as x
P=x.P;q=x.q;q129=x.q129;W=x.W;C=x.C;N=x.N;R=x.R;G=x.G;CP=x.CP;TR=x.TR;gam=x.gam;L=np.longdouble
# Reuse the already independently implemented full pressure integral/checker
# from Q129 (not its solver); new vertical proof audited separately below.
spec=importlib.util.spec_from_file_location('q135_q129_independent',P.parent/'Q-129/verify.py');iv=importlib.util.module_from_spec(spec);hold=sys.modules['model'];sys.modules['model']=q129
try:spec.loader.exec_module(iv)
finally:sys.modules['model']=hold
count=0;worst={}
def audit(k,z,tol):
 global count
 v=float(np.max(np.abs(z)));worst[k]=max(worst.get(k,0.),v);assert v<=tol,(k,v,tol);count+=1

def equal(k,a,b):
 global count
 assert np.array_equal(a,b),k;count+=1

def tt(A):
 c,i,f,H=A.T
 def inv(j):
  if f[j]==0:return TR+H[j]/(CP*(c[j]+i[j]))
  def fn(t):return CP*(c[j]+i[j]+f[j])*(t-TR)-f[j]*q.latent(t)-H[j]
  if abs(fn(85))<1e-6:return 85.
  if abs(fn(200))<1e-6:return 200.
  return brentq(fn,85,200,xtol=1e-11)
 return np.array([inv(j)for j in range(2)])
def decode(A):
 c,i,f,H=A.T;mass=c+i+f;n=c+gam*i;P=G*mass.sum();p=G*mass[1];t=tt(A);x=c/n;y=gam*i/n;sc=R*n*t/(G*mass);z=sc[0]*math.log(P/p);B=p*z;E=H+np.array([-B,B]);lm=np.array([(P*np.log(P)-p*np.log(p))/(P-p)-1,np.log(p)-1]);s=CP*(c+i)*np.log(t)-R*n*(lm+np.where(x>0,x*np.log(np.maximum(x,1e-300)),0)+np.where(y>0,y*np.log(np.maximum(y,1e-300)),0))
 for j in range(2):
  if f[j]>0:s[j]+=f[j]*(CP*np.log(t[j])-R*q.log_sat(t[j])-q.latent(t[j])/t[j])
 return dict(m=mass,n=n,P=P,p=p,t=t,z=z,E=E,S=float(s.sum()))

def derivatives(A,delta,t,quadcheck=False):
 """Independent full dS/dλ at variable Pi, thermal and pressure parts.
 This includes both changing mole stocks and changing pressure integral.
 No use of Q135's anomaly reduction to calculate the certificate.
 """
 B=A+t*delta;c,i,f,H=B.T;mass=(c+i+f).astype(L);n=c.astype(L)+L(gam)*i.astype(L);Cp=L(CP);RR=L(R);P=L(G)*mass.sum();p=L(G)*mass[1];d=delta.astype(L);dn=d[:,0]+L(gam)*d[:,1];dp=L(G)*d[1,:3].sum();aa=(P-p)/p
 ll=np.array([np.log(p)+(1+aa)*np.log1p(aa)/aa-1,np.log(p)-1],dtype=L)
 # Differentiate integral log(Pi+(Ps-Pi) y) over y in [0,1].
 derL=np.array([((1+aa)*np.log1p(aa)-aa)/(p*aa*aa),L(1)/p],dtype=L)
 if quadcheck:
  d0=quad(lambda u:(1-u)/float(p+(P-p)*u),0,1,epsabs=1e-13)[0];audit('pressure derivative quadrature',float(derL[0])-d0,2e-13)
 pD=-RR*np.sum(dn*ll+n*derL*dp,dtype=L)
 temp=tt(B);ft=L(0.)
 for j in range(2):
  T=L(temp[j]);dc,di,df,dh=d[j];ft+=dh/T
  for num,change,fac in ((L(c[j]),dc,L(1)),(L(gam)*L(i[j]),di,L(gam))):
   if change==0:continue
   if num<=0:
    if change>0:return L(np.inf),pD
    raise ValueError('derivative nonpositive donor')
   ft+=change*(Cp*np.log(T)-L(q.hg(float(T)))/T-RR*fac*np.log(num/n[j]))
  if df!=0:ft+=df*(Cp*np.log(T)-RR*L(q.log_sat(float(T)))-L(q.latent(float(T)))/T-L(q.hs(float(T)))/T)
 return ft,pD

def packet_check(A,B,h,info,proof):
 z=decode(A);zz=decode(B);mass=z['m'];d=(q129.FRACTION*mass.sum()-mass[0])*(-math.expm1(-q129.RATE*h));src=int(d>=0);dst=1-src;amount=abs(d);pack=A[src]*(amount/mass[src]);delta=np.zeros_like(A);delta[src]=-pack;delta[dst]=pack
 audit('actual proposed finite weight',d-info['proposed'],2e-14);assert src==info['donor'] and dst==info['receiver'];f=info['fraction'];assert 0<=f<=1 and abs(info['actual'])<=abs(d)+1e-12
 audit('actual packet amount',info['actual']-d*f,2e-14);audit('equal donor packet',pack*f-info['packet'],2e-8)
 if f==0:
  equal('blocked no-op',A,B);assert not len(proof)
  if info['mode']=='entropy_blocked' and info['derivative0'] is not None:
   # Only when initial particle thermal support exists.
   try:F,Pd=derivatives(A,delta,0.)
   except ValueError:return
   if np.isfinite(F+Pd):audit('blocked opening derivative',float(F+Pd)-info['derivative0'],1e-9)
  return
 assert info['mode'] in ('limited','full') and len(proof)>0
 audit('packet actual conservative state',B-(A+f*delta),2e-7);audit('complete component stock',B.sum(0)-A.sum(0),2e-6)
 audit('per layer weight delta',zz['m']-mass-np.array([d*f,-d*f]),2e-12);audit('column pressure unchanged',zz['P']-z['P'],2e-9)
 T=z['t'][src];tr=pack*f;gh=(tr[0]+tr[1])*CP*(T-TR);ss=tr[2]*CP*(T-TR);lh=-tr[2]*q.latent(T)if tr[2]>0 else 0.;pv=R*(tr[0]+gam*tr[1])*T
 audit('packet physical gas H',gh-info['packetGasH'],2e-6);audit('packet solid sensible',ss-info['packetSolidSensible'],2e-6);audit('packet solid latent',lh-info['packetSolidLatent'],2e-6);audit('packet H decomposition',tr[3]-gh-ss-lh,2e-6);audit('packet gas pV',pv-info['packetPV'],2e-6);audit('packet internal plus pV',info['packetInternal']+pv-tr[3],2e-6)
 w=.5*(z['p']+zz['p'])*(zz['z']-z['z']);phi=.5*(z['z']+zz['z'])*(zz['p']-z['p']);audit('physical pV interface work',w-info['work'],2e-6);audit('physical mass potential',phi-info['massPhi'],2e-6);audit('transport packet potential at interface',phi+G*d*f*.5*(z['z']+zz['z']),2e-6);audit('physical layer energy transfer',zz['E']-z['E']-(B[:,3]-A[:,3])-np.array([-w-phi,w+phi]),2e-6);audit('physical total E',zz['E'].sum()-z['E'].sum(),2e-6)
 audit('independent column entropy loss',min(0.,zz['S']-z['S']),1e-7);audit('reported entropy',zz['S']-z['S']-info['entropy0'],1e-7)
 # Verify all consecutive intervals cover exactly the accepted λ prefix,
 # and pressure direct derivative decomposition confirms stored lower bound.
 ends=[0.];minimum=np.inf;cache={}
 def der(t):
  if t not in cache:cache[t]=derivatives(A,delta,t,quadcheck=False)
  return cache[t]
 for a,b,lo in proof:
  assert a==ends[-1] and b>a and lo>=0;ends.append(b);F0,P0=der(a);F1,P1=der(b);lo2=F1+min(P0,P1);assert F1<=F0+1e-10,(F0,F1);audit('certified derivative lower bound',float(lo2)-lo,1e-9);minimum=min(minimum,lo);audit('independently negative certified bound',min(0.,float(lo2)),1e-9)
 assert ends[-1]==f
 audit('certificate min preserved',minimum-info['certMin'],1e-12);F0,P0=der(0.);F1,P1=der(f)
 if info['derivative0'] is not None:audit('opening derivative',float(F0+P0)-info['derivative0'],1e-9)
 if info['derivativeEnd'] is not None:audit('end derivative',float(F1+P1)-info['derivativeEnd'],1e-9)


def main():
 global count
 from run import CASES,FKEYS,MODES,SCALARS
 done=states=packets=proofs=sampled=0;rows=[]
 for case in CASES:
  name=case[0];r=json.loads((P/f'{name}.json').read_text());print('audit',name,flush=True)
  a=np.load(P/r['archive'],allow_pickle=False);assert x.sha(P/r['archive'])==r['sha'];parts=[]
  for p0 in r.get('verticalArchives')or[dict(name=r['verticalArchive'],sha=r['verticalSha'],bytes=r['verticalBytes'])]:
   p=P/p0['name'];assert p.stat().st_size==p0['bytes']<800000 and x.sha(p)==p0['sha']
   with np.load(p,allow_pickle=False)as f:parts.append({k:f[k].copy()for k in f.files})
  v={k:np.concatenate([z[k]for z in parts])for k in parts[0]};states0=a['states'];stats=a['stats'];rec=a['records'];warm=a['warm'];pairs=v['packets'];pr=v['proof'];before=v['before'];after=v['after'];equal('actual Q105 source',states0[0],q129.pack(*q129.initial(r['sourceIndex'])));assert len(stats)==r['steps'] and len(states0)==r['steps']+1 and len(pairs)==len(stats)*2*N;ix=lambda k:r['keys'].index(k)
  initial=iv.independent(states0[0]);prev=initial;net=0.
  # Group proof rows by exact step/stage/band for O(n) lookup.
  groups={}
  for p in pr:groups.setdefault(tuple(map(int,p[:3])),[]).append(p[3:])
  for i,s in enumerate(stats):
   z=iv.independent(states0[i+1]);states+=1;h=rec[i,1];net+=s[ix('net')];audit('step C NC',z['book'][:2]-initial['book'][:2],1e-8);audit('step energy',z['book'][2]-prev['book'][2]-s[ix('net')],2e-6);audit('cum energy',z['book'][2]-initial['book'][2]-net,2e-4);audit('post density',max(0.,max(z['D'])),3e-13)
   atm=W@(z['ice']-prev['ice']).sum(1);ground=W@(z['M']-prev['M']);delta=s[ix('upperDm')]+s[ix('lowerDm')]-s[ix('groundSnow')]-s[ix('warmSublime')];audit('air ice ledger',atm-delta,1e-8);audit('ground frost ledger',ground-s[ix('groundSnow')]-s[ix('surfaceDm')],1e-8);audit('pressure ground mass weight',W@(z['Ps']-prev['Ps'])+G*ground,2e-9)
   audit('transport S accepted guard',min(0.,s[ix('transportSmin')]),1e-7);audit('phase S accepted guard',min(0.,s[ix('localPhaseSmin')]),2e-7);audit('contact S accepted guard',min(0.,s[ix('contactSmin')]),1e-7)
   for j in range(2):
    AA,uu,mm=q129.unpack(before[i,j]);BB,vv,zz=q129.unpack(after[i,j]);equal('vertical ground U',uu,vv);equal('vertical ground M',mm,zz);full,_,_=x.OLD_VERTICAL(AA,h/2)
    for k in range(N):
     row=pairs[(i*2+j)*N+k];assert tuple(row[:3])==(i,j,k);d=dict(zip(FKEYS,row[4:4+len(FKEYS)]));d['mode']=MODES[int(row[3])];d['packet']=row[-4:];p=groups.get((i,j,k),[]);packet_check(AA[k],BB[k],h/2,d,p);packets+=1;proofs+=len(p)
     if d['mode']=='full':equal('full old raw packet exact',BB[k],full[k])
   if i in r['sampledStages']:
    # Actual corrected step replay plus independently reconstruct physical
    # pressure integrals on each representable stage; H/V raw can contain
    # unsupported hot solid so do not decode raw before warm projection.
    raw=a['stage_'+str(i)];A,U,M=q129.unpack(states0[i]);B,V,Z,ss,stage,keys,calls=x.step(A,U,M,h,x.q129.SOL[int(rec[i,2])],strict=True);equal('actual step stage replay',raw,stage);equal('actual corrected final replay',q129.pack(B,V,Z),states0[i+1]);sampled+=1
    last=states0[i];dd=dict(zip(keys,raw))
    for label in keys:
     if label.endswith('_raw'):continue
     cur=dd[label];iv.independent(cur,True)
     if label in ('V1','V2'):equal('direct vertical sample archived input',dd['H1'if label=='V1'else'C3'],before[i,0 if label=='V1'else 1]);equal('direct vertical sample archived output',dd[label+'_raw'],after[i,0 if label=='V1'else 1]);iv.check_warm(dd[label+'_raw'],cur)
     last=cur
   prev=z
  if r['status']=='pass':done+=1;assert abs(r['targetSeconds']-r['elapsedSeconds'])<1e-7
  else:
   bad=r['trialFailures'][-1];A,U,M=q129.unpack(states0[-1]);
   try:x.step(A,U,M,bad[2],q129.SOL[bad[1]],strict=True);raise AssertionError('missing repeatable blocker')
   except ValueError as ex:assert str(ex)==bad[3];count+=1
  rows.append(dict(name=name,status=r['status'],steps=r['steps'],seconds=r['elapsedSeconds'],sha=r['sha'],verticalSha=r['verticalSha']));a.close()
 # Nontrivial finite partial certificates from independent archived source cases.
 ctl=json.loads((P/'packet-controls.json').read_text());ar=np.load(P/'packet-controls.npz',allow_pickle=False)
 for i,d in enumerate(ctl):
  row=ar[str(i)];withsrc=np.load(P.parent/'Q-129'/f"{d['case']}.npz",allow_pickle=False);equal('actual packet heldout origin',row[0],withsrc['states'][d['row'],d['band']]);withsrc.close();packet_check(row[0,:8].reshape(2,4),row[1,:8].reshape(2,4),d['h'],d,d['proof']);
  if i<2:assert d['mode']=='limited' and 0<d['fraction']<1
  # Direct numerical derivative/pressure quadrature heldout at middle of path.
  if d['fraction']>0:
   A=row[0,:8].reshape(2,4);B=row[1,:8].reshape(2,4);delta=(B-A)/d['fraction'];u=d['fraction']/2;dh=min(1e-4,d['fraction']/4);f,pp=derivatives(A,delta,u,True);num=(decode(A+(u+dh)*delta)['S']-decode(A+(u-dh)*delta)['S'])/(2*dh);audit('heldout finite difference entropy derivative',num-float(f+pp),2e-5)
 # Exact failed original endpoint(s) and corrected trial replays.
 re=json.loads((P/'reproduce.json').read_text());raw=np.load(P/'reproduce.npz',allow_pickle=False);old=json.loads((P.parent/'Q-129/north337.json').read_text());oldRaw=np.load(P.parent/'Q-129'/old['archive'],allow_pickle=False)
 for t in re:
  key=t['trial'];v=raw[key+'_input'];equal('reproduction exact Q129 source',v,oldRaw['states'][0 if key=='first'else -1]);A,U,M=q129.unpack(v);ii=old['sourceIndex']+1;h=1200 if key=='first'else 75
  try:q129.step(A,U,M,h,q129.SOL[ii],strict=True);raise AssertionError('missing prior failure')
  except ValueError as ex:assert str(ex)==t['oldReason'];count+=1
  B,V,Z,s,stage,keys,calls=x.step(A,U,M,t['h'],q129.SOL[ii],strict=True);equal('corrected exact restart stages',stage,raw[key+str(int(t['h']))+'_newStages']);audit('corrected restart entropy',min(0.,s['transportSmin']),1e-7);audit('corrected restart density',max(0.,s['densityPost']),3e-13)
 sources=json.loads((P/'sources.json').read_text());root=P.parents[2]
 for name,digest in sources.items():assert x.sha(root/name)==digest;count+=1
 result=dict(checks=count+iv.count,cases=len(CASES),complete=done,rawStepStates=states,verticalPackets=packets,proofIntervals=proofs,sampledStages=sampled,heldoutPacketCount=len(ctl),sourceCount=len(sources),worst=worst,independentPressureWorst=iv.worst,rows=rows,modelSha=x.sha(P/'model.py'))
 (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result)
if __name__=='__main__':main()
