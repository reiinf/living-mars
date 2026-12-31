"""Actual Q105 last-year matched polar windows, no physical parameter fitting.
One macro exact baseline; four consecutive actual solar macros per sensitivity.
All actual 18 latitude cells, full Q105 horizontal/vertical/surface operators.
"""
from pathlib import Path
import numpy as np, importlib.util,sys,json,hashlib,time
P=Path(__file__).parent.resolve();D=P.parent
def load(name,path):
 q=importlib.util.spec_from_file_location(name,path);a=importlib.util.module_from_spec(q);sys.modules[name]=a;q.loader.exec_module(a);return a
m=load('q105_actual',D/'Q-105/model.py')
pure=load('q99_pure',D/'Q-99/phase.py')
variant=load('q111_variant',P/'latent-variant.py')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
F=m.q70.forcing(18,1374);N=18;G=m.G;AREA=m.AREA;CP=m.CP;TR=m.TR
W=np.array([v['w'] for v in F['grid']]);lat=np.array([v['lat'] for v in F['grid']])
g=F['noncondensables']['n']/F['noncondensables']['b'];C=np.full(N,250*np.sqrt(F['yearDays']*86400/np.pi));dt=F['dtSeconds'];SOL=np.asarray(F['normal'])[:,2:];END=np.asarray(F['end']);Horz=m.Horizontal(F['grid'],1e7,1e6)
# Load and reassemble exact Q105 archive, full chronological order from forcing.
M=json.loads((D/'Q-105/season-series-manifest.json').read_text());parts=[]
for c in M['chunks']:
 p=D/'Q-105'/c['name'];assert sha(p)==c['sha'];parts.append(np.load(p)['columns'])
Y=np.concatenate(parts);assert hashlib.sha256(Y.tobytes(order='C')).hexdigest()==M['arrays']['columns']['sha']
Y=Y[np.argsort(np.argsort(END))];assert np.array_equal(Y[:,0],END)
def initial(j):
 x=Y[j];cl,il,cu,iu,frost,Tg,Tl,Tu,*_=[x[1+N*i:1+N*(i+1)] for i in range(18)]
 AA=np.stack((np.stack((cl,cu),-1),np.stack((il,iu),-1),np.stack(((cl+il)*CP*(Tl-TR),(cu+iu)*CP*(Tu-TR)),-1)),-1)
 U=C*(Tg-TR)+frost*m.q70.hs(np.clip(Tg,85,200));return U,AA,frost.copy(),Tg.copy()
def state_metrics(U,A,M,T):
 s,Ta,Ps,Pi,Pc,Pu,nc,cn=m.vars(A,g);z=m.geometry(A,g)[0]
 E=U+A[:,:,2].sum(1)
 return dict(Ps=Ps.copy(),Pc=Pc.copy(),Pu=Pu.copy(),surfaceEF=nc[:,0]/.043,upperEF=nc[:,1]/.043,columnEF=cn/.043,height=z,contrast=m.contrast(A,g),frost=M.copy(),Tg=T.copy(),Tl=Ta[:,0],Tu=Ta[:,1],energy=E,lowerDeficit=Ta[:,0]-m.q70.tf(Pc),upperDeficit=Ta[:,1]-m.q70.tf(Pu))
def cap(M):return np.array([M[lat>0]@W[lat>0],M[lat<0]@W[lat<0]])*AREA/1e15
def donor(U,A,M,L):
 if L==1:return m.donor_phase(U,A,M,C,g)
 if L==0:return pure.solve(m,U,A,M,C,g)
 return variant.solve(m,U,A,M,C,g,latent_fraction=L)
def step(U,A,M,T,h,solar,cfg):
 phaseS=[];contactS=[];heatS=[];rawPre=[];rawPost=[];nAdjust=0;direct_dM=np.zeros(N);direct_latent=np.zeros(N);densityMax=0.
 i=0
 H,L,mix,bulk,con=cfg
 vr=0 if bulk is None else 1/(3600*bulk);mr=np.full(N,0 if mix is None else 1/(3600*mix))
 def eq(U,A,M,T):
  nonlocal nAdjust,densityMax
  for _ in range(40):
   U0,A0,M0,T0=U,A,M,T
   U,A,M,T,dm,pe,pmr,ds=donor(U,A,M,L);direct_dM[:]+=dm
   oldT,_=m.ground_state(U0,M0,C,T0)
   direct_latent[:]+=np.maximum(0,-dm)*(m.q70.latent(np.clip(oldT,85,200)))*L
   phaseS.extend(m.entropy_column(A,g)+m.ground_entropy(T,M,C)-m.entropy_column(A0,g)-m.ground_entropy(oldT,M0,C))
   e0=m.vars(A,g)[6][:,0]/.043;d0=m.contrast(A,g);densityMax=max(densityMax,float(d0.max()))
   if not con:
    rawPre.append(e0);rawPost.append(e0);return U,A,M,T
   B,s=m.adjust(A,g);e1=m.vars(B,g)[6][:,0]/.043
   rawPre.append(e0);rawPost.append(e1);contactS.extend(m.entropy_column(B,g)-m.entropy_column(A,g))
   nAdjust+=s['cells']
   if not s['cells']:return U,A,M,T
   A=B
  raise ValueError('coupled convection and frost did not settle')
 A0=A.copy();U0=U.copy();M0=M.copy();A,he,hg=Horz.transfer(A,h/2);A,ve,vg,d,swap=m.vertical(A,h/2,.08,vr,mr)
 U,A,M,T=eq(U,A,M,T)
 Ta=m.vars(A,g)[1];surf,air,olr,ASR,re=m.radiation(T,Ta,A,M,solar,W,lat,g,H=0.);s=A[:,:,:2].sum(axis=2)
 if np.any(abs(h*air/(CP*s))>20):raise ValueError('explicit air radiative step too large')
 U=U+h*surf;A=A.copy();A[:,:,2]+=h*air
 Un,B,hs=m.phase_kernel.sensible(m,U,A,M,C,h,g,K=H);heatS.append(hs['heatSMin']);U,A=Un,B
 U,A,M,T=eq(U,A,M,T)
 A,ve2,vg2,d,swap=m.vertical(A,h/2,.08,vr,mr);A,he2,hg2=Horz.transfer(A,h/2);U,A,M,T=eq(U,A,M,T)
 net=h*(W@(ASR-olr));E=float(W@(U+A[:,:,2].sum(1)-U0-A0[:,:,2].sum(1))-net);dC=float(W@(A[:,:,0].sum(1)+M-A0[:,:,0].sum(1)-M0));dI=float(W@(A[:,:,1].sum(1)-A0[:,:,1].sum(1)))
 if max(abs(dC),abs(dI))>1.e-8 or abs(E)>1e-4:raise ArithmeticError('finite ledger')
 if min(phaseS)<-1e-7 or (contactS and min(contactS)<-1e-7) or min(heatS)<-1e-7:raise ValueError('finite entropy stage')
 stats=dict(net=net,dE=E,dC=dC,dI=dI,phaseSMin=min(phaseS),contactSMin=min(contactS,default=0.),heatSMin=min(heatS),adjustCells=nAdjust,preEFMax=np.array(rawPre).max(0),postEFMax=np.array(rawPost).max(0),maxContactEFDrop=np.max(np.array(rawPre)-np.array(rawPost),axis=0),densityPreMax=densityMax,phaseDm=direct_dM,phaseLatent=direct_latent)
 return U,A,M,T,stats
# Fixed, non-calibrated hypotheses before outcomes. Bulk/eddy rates inherit Q105/Q93;
# H=0/1 bracket zero and 10× Q105 nominal; latent share 0/.5/1 finite conditional.
CONFIGS={
 'baseline':(.1,1,None,6,True),
 'eddy6h':(.1,1,6,6,True),
 'eddy30d':(.1,1,720,6,True),
 'bulkOff':(.1,1,None,None,True),
 'sensibleOff':(0.,1,None,6,True),
 'sensible10x':(1.,1,None,6,True),
 'latentSolid':(.1,0,None,6,True),
 'latentHalf':(.1,.5,None,6,True),
 'noConvDiagnostic':(.1,1,None,6,False),
 'halfDt':(.1,1,None,6,True),
}
WINDOWS=[('train','N85',215,85),('train','N75',235,75),('holdout','N65',245,65),('holdout','N55',265,55),('train','Ncap',337.5,85),('train','Scap',142.5,-85),('holdout','HEND',160,-55),('holdout','S75',80,-75),('holdout','S65',110,-65),('holdout','S55',100,-55),('train','Ncolumn',270,85),('train','Scolumn',90,-85)]
# If 4 steps cross chronology seam, skip (no fourth-year data available).
def find(target):return int(np.argmin(abs((END-target+180)%360-180)))
def pack_result(U,A,M,T,j):
 return np.r_[U,A.ravel(),M,T]
def next_full(U,A,M,T,j,cfg,half=False):
 # Use the actual Q105 adaptive subdivision; solar fixed on one macro.
 remain=dt;ss=[];retries=0
 while remain>1e-7:
  h=min(remain,dt/2) if half else remain
  while True:
   try:U,A,M,T,s=step(U,A,M,T,h,SOL[j],cfg);ss.append(s);break
   except (ValueError,FloatingPointError) as e:
    h*=.5;retries+=1
    if h<.01:raise ValueError(f'fail closed after {retries} retries: {e}')
  remain-=h
 return U,A,M,T,ss,retries
def main():
 t=time.process_time();raw={};out=[]
 for group,name,ls,latitude in WINDOWS:
  j=find(ls);assert j+4<len(END);ix=int(np.argmin(abs(lat-latitude)));U,A,M0,T=initial(j);ini=pack_result(U,A,M0,T,j);met0=state_metrics(U,A,M0,T)
  for cfgname,cfg in CONFIGS.items():
   V,B,M,Tg=U.copy(),A.copy(),M0.copy(),T.copy();rows=[ini];diag=[];r=0;err=[]
   try:
    for k in range(1,5):
     V,B,M,Tg,ss,re=next_full(V,B,M,Tg,j+k,cfg,cfgname=='halfDt');r+=re
     rows.append(pack_result(V,B,M,Tg,j+k));diag.extend(ss)
     x=initial(j+k);err.append(float(np.max(abs(pack_result(V,B,M,Tg,j+k)-pack_result(*x,j+k)))))
   except (ValueError,FloatingPointError) as e:
    out.append(dict(window=name,group=group,config=cfgname,status='fail closed',reason=str(e),completedMacros=len(rows)-1));continue
   met=state_metrics(V,B,M,Tg);maxpre=np.array([v['preEFMax']for v in diag]).max(0);maxpost=np.array([v['postEFMax']for v in diag]).max(0);maxdrop=np.array([v['maxContactEFDrop']for v in diag]).max(0)
   elt=dict(window=name,group=group,targetLs=ls,sourceLs=float(END[j]),endLs=float(END[j+4]),lat=latitude,config=cfgname,status='diagnostic unstable allowed' if not cfg[-1] else 'pass',completedMacros=4,accepted=len(diag),retries=r,initialEF=float(met0['surfaceEF'][ix]),endEF=float(met['surfaceEF'][ix]),initialFrost=float(M0[ix]),endFrost=float(M[ix]),initialColumnEF=float(met0['columnEF'][ix]),endColumnEF=float(met['columnEF'][ix]),endHeight=float(met['height'][ix]),initialContrast=float(met0['contrast'][ix]),endContrast=float(met['contrast'][ix]),globalDensityMax=float(max(met['contrast'])),maxPreAdjustEF=float(maxpre[ix]),maxPostAdjustEF=float(maxpost[ix]),maxContactEFDrop=float(maxdrop[ix]),maxAllPreEF=float(max(maxpre)),maxAllPostEF=float(max(maxpost)),endCaps=cap(M).tolist(),initialCaps=cap(M0).tolist(),endP=float(W@met['Ps']),initialP=float(W@met0['Ps']),maxCarbonLedger=max(abs(v['dC'])for v in diag),maxNCLedger=max(abs(v['dI'])for v in diag),maxEnergyLedger=max(abs(v['dE'])for v in diag),phaseEntropyMin=min(v['phaseSMin']for v in diag),contactEntropyMin=min(v['contactSMin']for v in diag),heatEntropyMin=min(v['heatSMin']for v in diag),adjustCells=sum(v['adjustCells']for v in diag),latentAtLat=float(sum(v['phaseLatent'][ix]for v in diag)),actualNetJm2=float(sum(v['net']for v in diag)),maxAbsoluteArchiveStateError=err)
   out.append(elt);key=name+'_'+cfgname;raw[key+'_states']=np.array(rows)
   # Stage ledgers and per-band directional phase/contact diagnostics, compact.
   raw[key+'_stage_scalar']=np.array([[v[k]for k in ('net','dE','dC','dI','phaseSMin','contactSMin','heatSMin','adjustCells','densityPreMax')]for v in diag])
   raw[key+'_stage_band']=np.array([[v[k]for k in ('preEFMax','postEFMax','maxContactEFDrop','phaseDm','phaseLatent')]for v in diag])
  print(name,'done',len(out),'elapsed CPU',time.process_time()-t,flush=True)
 # exact per-window compact archives, deterministic names
 manifest=[]
 for group,name,*_ in WINDOWS:
  p=P/f'windows-{name}.npz';subset={k:v for k,v in raw.items() if k.startswith(name+'_')};np.savez_compressed(p,**subset);assert p.stat().st_size<800000;manifest.append(dict(name=p.name,bytes=p.stat().st_size,sha=sha(p),arrays={k:dict(shape=list(v.shape),sha=hashlib.sha256(v.tobytes()).hexdigest())for k,v in subset.items()}))
 (P/'manifest.json').write_text(json.dumps(manifest,indent=2))
 (P/'results.json').write_text(json.dumps(dict(modelSha=sha(P/'model.py'),phaseVariantSha=sha(P/'latent-variant.py'),sources=dict(Q105Model=sha(D/'Q-105/model.py'),Q105Archive=sha(D/'Q-105/season-series-manifest.json')),configs=CONFIGS,windows=WINDOWS,dt=dt,cases=out,CPU=time.process_time()-t),indent=2,allow_nan=False))
if __name__=='__main__':main()
