"""Independent Q129 state/pressure/heat/transport audits of saved actual rows."""
from pathlib import Path
import hashlib,json,numpy as np,math
from scipy.integrate import quad
from scipy.optimize import brentq
import model as x
P=x.P;q=x.q;m=x.m;W=x.W;g=x.g;G=x.G;N=x.N;C=x.C;CP=q.CP;TR=q.TR;R=q.R
count=0;worst={}
def audit(k,z,tol):
 global count
 v=float(np.max(np.abs(z)));worst[k]=max(worst.get(k,0.),v);assert v<=tol,(k,v,tol);count+=1

def equal(k,a,b):
 global count
 assert np.array_equal(a,b),k;count+=1

def unpack(v):return v[:,:8].reshape(N,2,4),v[:,8],v[:,9]
def independent(v,quadrature=False):
 A,U,M=unpack(v);cc,ii,ff,HH=A.transpose(2,0,1);mass=cc+ii+ff;n=cc+g*ii;gas=cc+ii
 assert np.min(A[:,:,:3])>=0 and np.min(gas)>0 and np.min(M)>=0
 def dec(H,c,i,f):
  if f==0:return TR+H/(CP*(c+i))
  fn=lambda T:CP*(c+i+f)*(T-TR)-f*q.latent(T)-H
  if abs(fn(85))<=1e-6:return 85.
  if abs(fn(200))<=1e-6:return 200.
  return brentq(fn,85,200,xtol=1e-11)
 T=np.array([dec(h,c,i,f)for h,c,i,f in zip(HH.flat,cc.flat,ii.flat,ff.flat)]).reshape(N,2)
 def decg(u,ice,c):
  if ice==0:return TR+u/c
  fn=lambda t:c*(t-TR)+ice*(CP*(t-TR)-q.latent(t))-u
  if abs(fn(85))<1e-6:return 85.
  if abs(fn(200))<1e-6:return 200.
  return brentq(fn,85.,200.,xtol=1e-11)
 Tg=np.array([decg(u,ice,c)for u,ice,c in zip(U,M,C)])
 assert np.all((ff==0)|((T>=85-1e-10)&(T<=200+1e-10))) and np.all((T>=80-1e-10)&(T<=400+1e-10));assert np.all((M==0)|((Tg>=85-1e-10)&(Tg<=200+1e-10)))
 Ps=G*mass.sum(1);Pi=G*mass[:,1];pc=np.column_stack((Ps,Pi))*cc/n;scale=R*n*T/(G*mass);z=scale[:,0]*np.log(Ps/Pi)
 # Independently integrate physical potential and ln(p); pressure-weighted
 # analytical expression for every state, regularized direct quadrature for
 # every sampled stage to avoid relying on Q117 geometry.
 ml=np.column_stack(((Ps*np.log(Ps)-Pi*np.log(Pi))/(Ps-Pi)-1,np.log(Pi)-1))
 if quadrature:
  mlq=np.array([[quad(lambda t:2*t*math.log(lo+(hi-lo)*t*t),0.,1.,epsabs=1e-11)[0]for lo,hi in ((p,P),(0.,p))]for p,P in zip(Pi,Ps)])
  audit('pressure log quadrature',ml-mlq,2e-10);ml=mlq
 zm=np.column_stack((scale[:,0]*(np.log(Ps)-ml[:,0]),z+scale[:,1]*(np.log(Pi)-ml[:,1])));PV=R*n*T;E=HH-PV+G*mass*zm
 SF=lambda t:CP*np.log(t)-R*q.log_sat(t)-q.latent(t)/t
 a=cc/n;b=g*ii/n;mix=np.where(a>0,a*np.log(np.maximum(a,1e-300)),0)+np.where(b>0,b*np.log(np.maximum(b,1e-300)),0)
 S=CP*gas*np.log(T)-R*n*(ml+mix);f=ff>0;S[f]+=ff[f]*SF(T[f]);s=S.sum(1)+C*np.log(Tg);f=M>0;s[f]+=M[f]*SF(Tg[f]);contrast=(scale[:,0]-scale[:,1])/scale.max(1)
 book=np.array([W@(cc.sum(1)+ff.sum(1)+M),W@ii.sum(1),W@(E.sum(1)+U)])
 return dict(A=A,U=U,M=M,T=T,Tg=Tg,Ps=Ps,Pi=Pi,pc=pc,z=z,E=E,S=s,book=book,D=contrast,ice=ff)

def check_warm(raw,post):
 A,U,M=unpack(raw);B,V,Z=unpack(post);equal('warm ground U',U,V);equal('warm ground M',M,Z);dm=[]
 for j in range(N):
  for k in range(2):
   c,i,f,H=A[j,k];b=B[j,k]
   if f>0 and H>CP*(c+i+f)*(200.-TR)-f*q.latent(200.)+1e-6:
    T=TR+H/(CP*(c+i+f));P=G*(A[j,:,:3].sum()if k==0 else A[j,1,:3].sum());pc=P*(c+f)/(c+f+g*i);assert 200<=T<=400 and pc<=math.exp(q.log_sat(200.));equal('warm finite complete sublimation',b,np.array([c+f,i,0.,H]));dm.append([j,k,f,T,pc,H-(CP*(c+i+f)*(200.-TR)-f*q.latent(200.))])
   else:equal('warm unaffected exact',A[j,k],b)
 audit('warm loaded stock',A[:,:,:3].sum(2)-B[:,:,:3].sum(2),3e-13);equal('warm enthalpy',A[:,:,3],B[:,:,3]);return dm

def stage_sample(v,stage,h,ii,cloud,contacts,warm,savedRows):
 labels=x.runlabels if hasattr(x,'runlabels') else ['H1_raw','H1','V1_raw','V1','C1','P1','C2','RAD','P2','C3','V2_raw','V2','H2_raw','H2','C4']
 before=independent(v,True);stages=dict(zip(labels,stage));prev=v;expectedRows=[]
 for k in labels:
  cur=stages[k]
  if k.endswith('_raw'):
   # Mixed transport donor packet implemented independently using the original
   # Q105 tracer matrix and scalar pair composition/flux path.
   A,U,M=unpack(prev);B,V,Z=unpack(cur);equal('transport not ground U',U,V);equal('transport not ground M',M,Z)
   if not np.any(A[:,:,2]):
    if k[0]=='H':Y,_,_=x.Horz.transfer(A[:,:,[0,1,3]],h/2)
    else:Y,*_=m.vertical(A[:,:,[0,1,3]],h/2,x.FRACTION,x.RATE,np.zeros(N))
    equal('actual Q105 dry transport',B[:,:,[0,1,3]],Y);audit('dry solid zero',B[:,:,2],0.)
   elif k[0]=='V':
    Y=A.copy()
    for j in range(N):
     s=A[j,:,:3].sum(1);d=(x.FRACTION*s.sum()-s[0])*(-math.expm1(-x.RATE*h/2));src=int(d>=0);dst=1-src;packet=A[j,src]*(abs(d)/s[src]);Y[j,src]-=packet;Y[j,dst]+=packet
    audit('mixed vertical independent',B-Y,1e-7)
   else:
    X=W[:,None]*A.reshape(N,8);Mtx=x.Horz.tracer.matrix(h/4);X=Mtx@X;hh=h/2;n=max(1,int(np.ceil(hh*np.max(x.Horz.rate)/.5)));dt=hh/n
    def pair(j,t):
     for ia in j:
      ib=ia+1;s=X[:,[0,1,2,4,5,6]].sum(1);a,b=x.Horz.a[ia],x.Horz.a[ib];d=(s[ia]/a-s[ib]/b)*(a*b/(a+b))*(-math.expm1(-x.Horz.rate[ia]*t));src=ia if d>=0 else ib;dst=ib if d>=0 else ia;packet=X[src]*(abs(d)/s[src]);X[src]-=packet;X[dst]+=packet
    for _ in range(n):pair(x.Horz.even,dt/2);pair(x.Horz.odd,dt);pair(x.Horz.even,dt/2)
    X=Mtx@X;Y=(X/W[:,None]).reshape(N,2,4);audit('mixed horizontal independent',B-Y,1e-7)
   raw=cur;old=independent(prev,True);continue
  if k in ('H1','V1','H2','V2'):
   expectedRows.extend([[('H1','V1','V2','H2').index(k),*v]for v in check_warm(raw,cur)]);now=independent(cur,True)
   audit('transport global C NC E',now['book']-old['book'],2e-6)
   if contacts:audit('transport+warm entropy loss',min(0.,W@(now['S']-old['S'])),1.02e-7)
  elif k.startswith('C'):
   old=independent(prev,True);now=independent(cur,True)
   if contacts:
    audit('contact layer mass',old['A'][:,:,:3].sum(2)-now['A'][:,:,:3].sum(2),3e-12);audit('contact species',old['A'][:,:,:3].sum(1)-now['A'][:,:,:3].sum(1),3e-12);audit('contact post inversion',max(0.,max(now['D'])),3e-13);audit('contact entropy loss',min(0.,min(now['S']-old['S'])),1.05e-7)
   else:equal('no contact',prev,cur)
   audit('contact energy column',now['E'].sum(1)-old['E'].sum(1),2e-6)
  elif k.startswith('P'):
   old=independent(prev,True);now=independent(cur,True);A,U,M=unpack(prev)
   for j in range(N):
    B,V,Z,d=q.step(A[j],U[j],M[j],C[j],h/2,x.TAU,x.RAD if cloud else None,cloud=cloud,couple=True,both=cloud);equal('actual Q117 finite source replay',cur[j],q.vec(B,V,Z))
   audit('phase entire energy',now['E'].sum(1)+now['U']-old['E'].sum(1)-old['U'],3e-6);audit('phase full entropy loss',min(0.,min(now['S']-old['S'])),2.05e-7)
  elif k=='RAD':
   old=independent(prev,True);now=independent(cur,True);A,U,M=unpack(prev);B,V,Z=unpack(cur);surf,air,lw,sw,re=m.radiation(old['Tg'],old['T'],A[:,:,[0,1,3]],M,x.SOL[ii],W,x.lat,g,H=0.)
   equal('radiation no material',A[:,:,:3],B[:,:,:3]);equal('radiation no frost',M,Z);audit('finite Q105 radiative air',A[:,:,3]+h*air-B[:,:,3],2e-6);audit('finite Q105 radiative ground',U+h*surf-V,2e-6);audit('actual radiation total',now['book'][2]-old['book'][2]-h*(W@(sw-lw)),2e-6)
  prev=cur
 if expectedRows:audit('warm saved diagnostics',np.array(expectedRows)-savedRows,1e-8)
 else:assert not len(savedRows)
 return stages['C4']

def main():
 global count
 from run import CASES,SCALARS
 done=0;stageCount=0;states=0;report=[]
 for case in CASES:
  name=case[0];meta=P/f'{name}.json';assert meta.exists(),name;r=json.loads(meta.read_text());path=P/r['archive'];audit('raw archive size',path.stat().st_size-r['bytes'],0.);assert x.sha(path)==r['sha']
  with np.load(path,allow_pickle=False) as a:
   state=a['states'];stats=a['stats'];rec=a['records'];warm=a['warm'];equal('actual Q105 source',state[0],x.pack(*x.initial(r['sourceIndex'])));assert len(state)==r['steps']+1 and len(stats)==r['steps'];keys=r['keys'];ix=lambda k:keys.index(k)
   opening=independent(state[0]);prev=opening;net=0.
   for i,raw in enumerate(state[1:]):
    st=stats[i];z=independent(raw);states+=1;h=rec[i,1];net+=st[ix('net')]
    audit('per step mass CO2 NC',z['book'][:2]-opening['book'][:2],1e-8);audit('per step global E',z['book'][2]-prev['book'][2]-st[ix('net')],2e-6);audit('cumulative energy',z['book'][2]-opening['book'][2]-net,2e-4)
    # Separate atmospheric ice and deposited frost; horizontal and vertical
    # exchange cancel only globally, so do not sum overlapping upperFall.
    atm=float(W@(z['ice']-prev['ice']).sum(1));ground=float(W@(z['M']-prev['M']));delta=st[ix('upperDm')]+st[ix('lowerDm')]-st[ix('groundSnow')]-st[ix('warmSublime')]
    audit('independent atmospheric ice ledger',atm-delta,1e-8);audit('independent ground frost ledger',ground-st[ix('groundSnow')]-st[ix('surfaceDm')],1e-8);audit('pressure frost weight identity',W@(z['Ps']-prev['Ps'])+G*ground,2e-9)
    if r['contacts']:
     audit('positive post contrast',max(0.,max(z['D'])),3e-13);audit('recorded contact entropy negative',min(0.,st[ix('contactSmin')]),1e-7);audit('recorded material phase entropy negative',min(0.,st[ix('localPhaseSmin')]),2e-7);audit('recorded transport entropy negative',min(0.,st[ix('transportSmin')]),1e-7)
    if i in r['sampledStages']:
     sampled=a['stage_'+str(i)];sw=warm[warm[:,0]==i,1:];last=stage_sample(state[i],sampled,h,int(rec[i,2]),r['cloud'],r['contacts'],r['warm'],sw);equal('sampled final exact',last,raw);stageCount+=1
    audit('warm stage count ledger',np.count_nonzero(warm[:,0]==i)-st[ix('warmCount')],0.)
    if len(warm):audit('warm per band kg ledger',sum(W[int(v[2])]*v[4]for v in warm[warm[:,0]==i])-st[ix('warmSublime')],1e-10)
    prev=z
   if r['status']=='fail closed':
    # Exact same first or last rejected trial from last accepted prefix; no
    # rejected state silently used. Compare exact category and blocking guard.
    failure=r['trialFailures'][-1];A,U,M=unpack(state[-1])
    try:x.step(A,U,M,float(failure[2]),x.SOL[int(failure[1])],r['cloud'],r['contacts'],strict=r['contacts'],rad=x.RAD,warm=r['warm']);raise AssertionError('missing repeatable blocker')
    except ValueError as ex:assert str(ex)==failure[3],(str(ex),failure[3]);count+=1
   else:assert abs(r['elapsedSeconds']-r['targetSeconds'])<1e-7;done+=1
   report.append(dict(name=name,status=r['status'],steps=r['steps'],seconds=r['elapsedSeconds'],sha=r['sha']))
 # Two independently evaluated rejected trial diagnostics. These are never
 # accepted states; compare archived actual prefix and the exact bulk sign.
 bk=json.loads((P/'blocker.json').read_text());n337=json.loads((P/'north337.json').read_text())
 with np.load(P/'blocker.npz',allow_pickle=False) as dat,np.load(P/'north337.npz',allow_pickle=False) as accepted:
  for trial,idx in [('first',0),('last',-1)]:
   inp=dat[trial+'_input'];equal('rejected input from prefix',inp,accepted['states'][idx]);st=dict(zip(['H1_raw','H1','V1_raw','V1','C1','P1','C2','RAD','P2','C3','V2_raw','V2','H2_raw','H2','C4'],dat[trial+'_stage']));
   for b in [r for r in bk['rows']if r['trial']==trial]:
    old={'H1':inp,'V1':st['H1'],'V2':st['C3'],'H2':st['V2']}[b['stage']];new=st[b['stage']];aa=independent(old,True);zz=independent(new,True);ds=zz['S']-aa['S'];audit('rejected trial entropy reproduction',W@ds-b['weightedS'],1e-10);audit('rejected band entropy reproduction',ds-np.array([v['S']for v in b['bands']]),1e-10)
   assert min(r['weightedS'] for r in bk['rows']if r['trial']==trial)<-1e-7;count+=1
 sources=json.loads((P/'sources.json').read_text());root=P.parents[2]
 for name,digest in sources.items():assert x.sha(root/name)==digest;count+=1
 result=dict(checks=count,cases=len(CASES),completed=done,rawStepStates=states,sampledStages=stageCount,sourceCount=len(sources),worst=worst,rows=report,modelSha=x.sha(P/'model.py'))
 (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result)
if __name__=='__main__':main()
