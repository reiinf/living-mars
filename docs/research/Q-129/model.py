"""Q129 actual Q105 solar/transport + Q117 atmospheric ice + Q123 contact.
Conditional transparent-cloud short seasonal windows; NOT a season forecast.
"""
from pathlib import Path
import sys,importlib.util,numpy as np,math,json,hashlib,time
P=Path(__file__).parent.resolve();D=P.parent
spec=importlib.util.spec_from_file_location('q129_q123',D/'Q-123/model.py');x=importlib.util.module_from_spec(spec);sys.modules[spec.name]=x;spec.loader.exec_module(x)
q=x.q; m=q.m; base=q.q; C=base.C;W=base.W;lat=base.lat;N=base.N;F=base.F;g=base.g;G=m.G;AREA=m.AREA;DT=base.dt;SOL=base.SOL;END=base.END
Horz=base.Horz;RATE=1/(6*3600);FRACTION=.08;TAU=600.;RAD=32e-6

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def pack(A,U,M):return np.column_stack((A.reshape(N,8),U,M))
def unpack(v):return v[:,:8].reshape(N,2,4).copy(),v[:,8].copy(),v[:,9].copy()
def initial(j):
 U,A,M,T=base.initial(j);B=np.zeros((N,2,4));B[:,:,[0,1,3]]=A;return B,U,M

def books(A,U,M):return np.array([W@(A[:,:,0].sum(1)+A[:,:,2].sum(1)+M), W@A[:,:,1].sum(1), W@(A[:,:,3].sum(1)+U)])
def ent(A,U,M):
 # Exactly Q117 S; vector dry path only for no-solid rows and same common gauge.
 out=np.empty(N);dry=np.all(A[:,:,2]==0,axis=1)
 if dry.any():
  AD=A[dry][:,:,[0,1,3]];tg=np.array([q.soil(U[j],M[j],C[j])for j in np.flatnonzero(dry)])
  out[dry]=m.entropy_column(AD,g)+m.ground_entropy(tg,M[dry],C[dry])
 for j in np.flatnonzero(~dry):out[j]=q.entropy(A[j],U[j],M[j],C[j])
 return out

def geometry(A,U,M):
 aa=[q.geom(v)for v in A];T=np.array([a['t']for a in aa]);Tg=np.array([q.soil(U[j],M[j],C[j])for j in range(N)]);P=np.array([a['p']for a in aa]);pc=np.array([a['pc']for a in aa]);S=np.array([a['scale']for a in aa]);height=np.array([a['z']for a in aa]);B=np.array([a['B']for a in aa]);E=np.array([a['E']for a in aa]);contr=(S[:,0]-S[:,1])/S.max(1)
 return dict(T=T,Tg=Tg,P=P,Pc=pc,contrast=contr,height=height,B=B,E=E)

def horizontal(A,h):
 """Actual Q105 normalized total weight gradient, shared donor packets of
 8 fields instead of 6, same latitude grid/conductance/Strang ordering.
 No new transport parameter, no active cloud slip horizontally (conditional).
 """
 if not np.any(A[:,:,2]):
  B,e,gross=Horz.transfer(A[:,:,[0,1,3]],h);Y=A.copy();Y[:,:,[0,1,3]]=B;return Y,e,gross
 X=W[:,None]*A.reshape(N,8);before=X.copy();M=Horz.tracer.matrix(h/2);X=M@X;steps=max(1,int(np.ceil(h*np.max(Horz.rate)/.5)));dt=h/steps;gross=0.
 def pair(j,t):
  nonlocal gross
  if not len(j):return
  o=j+1;s=X[:,[0,1,2,4,5,6]].sum(1);a,b=Horz.a[j],Horz.a[o];f=(s[j]/a-s[o]/b)*(a*b/(a+b))*(-np.expm1(-Horz.rate[j]*t));donor=np.where(f>=0,j,o);recv=np.where(f>=0,o,j);frac=np.divide(abs(f),s[donor],out=np.zeros_like(f),where=s[donor]>0);gross=max(gross,float(frac.max()))
  if np.any(frac<0)|np.any(frac>1):raise ValueError('horizontal donor')
  z=frac[:,None]*X[donor];X[donor]-=z;X[recv]+=z
 if np.max(Horz.rate)>0:
  for _ in range(steps):pair(Horz.even,dt/2);pair(Horz.odd,dt);pair(Horz.even,dt/2)
 X=M@X;e=float(np.max(abs(X.sum(0)-before.sum(0))/np.maximum(1,abs(before).sum(0))))
 Y=(X/W[:,None]).reshape(A.shape)
 if np.any(Y[:,:,:3]<0) or e>2e-13:raise ValueError('horizontal finite stock guard')
 return Y,e,gross

def vertical(A,h):
 """Actual Q105 no-eddy bulk 6 h relaxation to .08 of loading weight.
 All 4 fields accompany donor. Loaded mass replaces dry weight; no extra rate.
 """
 if not np.any(A[:,:,2]):
  B,e,gross,_,_=m.vertical(A[:,:,[0,1,3]],h,FRACTION,RATE,np.zeros(N));Y=A.copy();Y[:,:,[0,1,3]]=B;return Y,e,gross
 B=A.copy();s=B[:,:,:3].sum(2);tot=s.sum(1);d=(FRACTION*tot-s[:,0])*(-np.expm1(-RATE*h));src=(d>=0).astype(int);dst=1-src;j=np.arange(N);f=np.divide(abs(d),s[j,src],out=np.zeros_like(d),where=s[j,src]>0)
 if np.any(f<0)|np.any(f>1):raise ValueError('vertical donor')
 z=f[:,None]*B[j,src];B[j,src]-=z;B[j,dst]+=z;e=float(np.max(abs(B.sum(1)-A.sum(1))/np.maximum(1.,abs(A).sum(1))))
 if np.any(B[:,:,:3]<0) or e>2e-13:raise ValueError('vertical finite stock guard')
 return B,e,float(f.max())

def contact(A,U,M,enabled=True):
 B=A.copy();dS=[];before=[];after=[];counts=[0,0,0];heat=packet=0.;work=0.
 for j in range(N):
  D=x.contrast(A[j]);before.append(D)
  if not enabled:after.append(D);dS.append(0.);continue
  Bb,st=x.adjust(A[j],U[j],M[j],C[j]);
  if st['status']!='pass':raise ValueError(f'band{j} contact {st["mode"]}: '+str(st['attempts']))
  B[j]=Bb;after.append(st['contrastAfter']);dS.append(st['dS']);heat+=W[j]*st['heatJm2'];packet+=W[j]*st['packetKgM2'];work+=W[j]*st.get('workJm2',0.);counts[0]+=st['mode']=='Q105 exact';counts[1]+=st['mode']=='heat';counts[2]+=st['mode']=='packet'
 return B,dict(Smin=float(min(dS)),Sgain=float(W@dS),pre=float(max(before)),post=float(max(after)),counts=counts,heat=float(heat),packet=float(packet),work=float(work))

def phase(A,U,M,h,enabled=True,rad=RAD):
 """Actual Q117 finite donor phase, drag, surface and heat one half-level.
 Directional cloud/ground pathways separate; no cloud optical energy added.
 """
 B=A.copy();V=U.copy();Z=M.copy();fields=('upperDm','lowerDm','upperFall','groundSnow','surfaceDm','sensibleHeat','dS','contrast');data=[]
 for j in range(N):
  try:b,v,z,d=q.step(A[j],U[j],M[j],C[j],h,TAU,rad if enabled else None,cloud=enabled,couple=True,both=enabled)
  except (ValueError,FloatingPointError) as e:raise ValueError(f'band{j} Q117 phase/settle: {e}') from e
  B[j]=b;V[j]=v;Z[j]=z;data.append([d[k]for k in fields])
 return B,V,Z,np.asarray(data)

def warm_project(A,enabled=True):
 """Combined transport/phase continuation ONLY for unrepresentable hot-solid
 recipient. Complete vaporization uses conserved incoming H, no intermediate
 solid EOS above 200 K, and strict all-gas warm frost-free complementarity.
 Cloud gas/solid trajectory inside transfer not resolved; entropy audit is
 over entire closed transport+projection stage. Cold unsupported states fail.
 """
 B=A.copy();dm=np.zeros((N,2));warm=[]
 for j in range(N):
  for k in range(2):
   a=B[j,k];c,i,f,H=a
   if f<=0:continue
   if H>q.H(200.,c+i,f)+1e-6:
    gas=c+i+f;T= q.TR+H/(q.CP*gas)
    P=q.G*(B[j,:,:3].sum() if k==0 else B[j,1,:3].sum());pc=P*(c+f)/(c+f+q.gam*i)
    if not enabled or not (200.<=T<=400. and pc<=math.exp(q.log_sat(200.))):raise ValueError(f'band{j} layer{k} unsupported hot-solid packet H={H:.14g} f={f:.14g} allgasT={T:.14g} Pc={pc:.14g}')
    B[j,k,0]+=f;B[j,k,2]=0.;dm[j,k]=f;warm.append([j,k,float(f),float(T),float(pc),float(H-q.H(200.,c+i,f))])
 return B,dm,warm

def step(A,U,M,h,solar,cloud=True,contacts=True,strict=False,rad=RAD,warm=True):
 """Actual seasonal operators: half H, V; half phase/settling; contact;
 actual Q105 radiative forcing over h; half phase/contact; half V,H; contact.
 Cloud opacity is BY DESIGN excluded (no coefficient assumed); loaded weight
 enters transport/geometry, gas-only optical shares enter actual Q105 radiation.
 """
 A0=A.copy();U0=U.copy();M0=M.copy();bk0=books(A,U,M);start=geometry(A,U,M);A1=A.copy();stage=[];transport=[];cl=[];events=[];warmRows=[];warmDm=np.zeros((N,2))
 def addc(label):
  nonlocal A
  A,k=contact(A,U,M,contacts);cl.append(k);stage.append(pack(A,U,M));events.append(label)
 def addt(label,fn):
  nonlocal A
  s0=ent(A,U,M);raw,e,d=fn(A,h/2);A,dm,w=warm_project(raw,warm);warmDm[:]+=dm;warmRows.extend([[label,*v]for v in w]);s1=ent(A,U,M);ds=float(W@(s1-s0));transport.append([e,d,ds,float(min(s1-s0))]);stage.append(pack(raw,U,M));events.append(label+'_raw');stage.append(pack(A,U,M));events.append(label)
  if strict and ds < -1e-7:raise ValueError(f'{label} weighted transport entropy decreases {ds:.12g} J/m²K')
 def addp(label):
  nonlocal A,U,M
  A,U,M,data=phase(A,U,M,h/2,cloud,rad);stage.append(pack(A,U,M));events.append(label);return data
 addt('H1',horizontal);addt('V1',vertical);addc('C1');p1=addp('P1');addc('C2')
 met=geometry(A,U,M);gas=A[:,:,[0,1,3]];surf,air,lw,sw,re=m.radiation(met['Tg'],met['T'],gas,M,solar,W,lat,g,H=0.)
 if np.any(abs(h*air/(q.CP*A[:,:,:2].sum(2)))>20.):raise ValueError('explicit air radiative step too large')
 A=A.copy();U=U+h*surf;A[:,:,3]+=h*air;geometry(A,U,M);stage.append(pack(A,U,M));events.append('RAD');p2=addp('P2');addc('C3');addt('V2',vertical);addt('H2',horizontal);addc('C4')
 end=geometry(A,U,M);bk=books(A,U,M);external=float(h*(W@(sw-lw)));res=bk-bk0-np.array([0.,0.,external]);
 if max(abs(res[:2]))>1e-8 or abs(res[2])>2e-4 or re>1e-9:raise ValueError('closed global C/NC/energy guard '+str(res))
 P0=start['P'][:,1];P1=end['P'][:,1];z0=start['height'];z1=end['height'];work=.5*(P0+P1)*(z1-z0);phi=.5*(z0+z1)*(P1-P0);de=end['E']-start['E'];dH=A[:,:,3]-A0[:,:,3];workRes=float(np.max(abs(de-dH-np.column_stack((-work-phi,work+phi)))))
 if workRes>2e-6:raise ValueError('common interface work ledger')
 if contacts and np.max(end['contrast'])>x.TOL:raise ValueError('unresolved inversion')
 tr=np.array(transport);pa=p1+p2;stats=dict(h=h,net=external,lw=float(h*(W@lw)),sw=float(h*(W@sw)),dC=float(res[0]),dNC=float(res[1]),dE=float(res[2]),radResidual=float(re),airMaxRadK=float(np.max(abs(h*air/(q.CP*A[:,:,:2].sum(2))))),workRes=workRes,work=float(W@work),massPhi=float(W@phi),transportRel=float(tr[:,0].max()),donorFrac=float(tr[:,1].max()),transportSmin=float(tr[:,2].min()),transportSGain=float(tr[:,2].sum()),transportNeg=int(np.sum(tr[:,2]<-1e-7)),warmCount=len(warmRows),warmSublime=float(W@warmDm.sum(1)),warmRows=warmRows,localPhaseSmin=float(min(p1[:,6].min(),p2[:,6].min())),phaseSGain=float(W@pa[:,6]),contactSmin=min(c['Smin']for c in cl),contactSGain=sum(c['Sgain']for c in cl),contacts=np.sum([c['counts']for c in cl],axis=0).tolist(),contactHeat=sum(c['heat']for c in cl),contactPacket=sum(c['packet']for c in cl),densityPre=max(c['pre']for c in cl),densityPost=float(end['contrast'].max()),upperDm=float(W@pa[:,0]),lowerDm=float(W@pa[:,1]),upperFall=float(W@pa[:,2]),groundSnow=float(W@pa[:,3]),surfaceDm=float(W@pa[:,4]),heat=float(W@pa[:,5]))
 return A,U,M,stats,np.array(stage),events

def metrics(A,U,M):
 z=geometry(A,U,M);c,i,f=A[:,:,:3].transpose(2,0,1);gas=c+i;EF=g*i/(c+g*i)/.043;colEF=g*i.sum(1)/(c.sum(1)+g*i.sum(1))/.043
 caps=np.array([W[lat>0]@M[lat>0],W[lat<0]@M[lat<0]])*AREA/1e15
 return dict(P=float(W@z['P'][:,0]),caps=caps.tolist(),cloudGlobalKg=float(W@f.sum(1))*AREA,cloudMax=float(f.max()),upperIceKgM2=float(W@f[:,1]),lowerIceKgM2=float(W@f[:,0]),density=float(z['contrast'].max()),airTmin=float(z['T'].min()),airTmax=float(z['T'].max()),groundTmin=float(z['Tg'].min()),groundTmax=float(z['Tg'].max()),surfaceEFmax=float(EF[:,0].max()),colEFmax=float(colEF.max()),northPairedIcyCells=int(np.count_nonzero((lat>=50)&(M>1)&(EF[:,0]>=6)&(EF[:,0]<=9)&(colEF>=1)&(colEF<=2)&(z['height']<2000))),surfaceEF=EF[:,0].tolist(),columnEF=colEF.tolist(),heights=z['height'].tolist())

def pilot():
 j=base.find(270);A,U,M=initial(j);t=time.process_time()
 for h in (120,600,1200):
  try:B,V,Z,st,stg,keys=step(A,U,M,h,SOL[j+1]);print(h,st,metrics(B,V,Z)['cloudGlobalKg'],'CPU',time.process_time()-t,flush=True)
  except ValueError as e:print(h,'FAIL',str(e),flush=True)
if __name__=='__main__':pilot()
