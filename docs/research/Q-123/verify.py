"""Independent Q123 reconstruction from raw packet and feedback arrays.
Pressure integrals and scalar temperature inversions; no use of model.geometry.
"""
from pathlib import Path
import hashlib, json, math, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import model as x
P=x.P;q=x.q;R=q.R;G=q.G;CP=q.CP;TR=q.TR;gam=q.gam
count=0;worst={}
def audit(k,z,tol):
 global count
 v=float(np.max(np.abs(z)));worst[k]=max(worst.get(k,0.),v);assert v<=tol,(k,v,tol);count+=1

def eq(k,a,b):
 global count
 assert np.array_equal(a,b),k;count+=1

def sice(t):return CP*math.log(t)-R*q.log_sat(t)-q.latent(t)/t
def tt(h,c,i,f):
 if f==0:return TR+h/(CP*(c+i))
 # Independent enthalpy formula; brent tolerates exact endpoints independently.
 fn=lambda T:CP*(c+i+f)*(T-TR)-f*q.latent(T)-h
 if abs(fn(85))<=1e-6:return 85.
 if abs(fn(200))<=1e-6:return 200.
 return brentq(fn,85,200,xtol=1e-11)
def decode(row,C):
 A=np.asarray(row[:8]).reshape(2,4);U,M=row[8:];c,i,f,h=A.T;m=c+i+f;n=c+gam*i
 assert np.min(A[:,:3])>=0 and min(m)>0 and min(c+i)>0 and M>=0
 T=np.array([tt(h[j],c[j],i[j],f[j])for j in range(2)])
 Tg=TR+U/C if M==0 else brentq(lambda t:C*(t-TR)+M*(CP*(t-TR)-q.latent(t))-U,85,200,xtol=1e-11)
 assert np.all((f==0)|((T>=85-1e-10)&(T<=200+1e-10))) and np.all((T>=80-1e-10)&(T<=400+1e-10))
 Ps=G*m.sum();Pi=G*m[1];r=R*n/m;scale=r*T/G;z=scale[0]*math.log(Ps/Pi)
 # Direct pressure integral of log p via q=t² regularization at p=0.
 meanLog=np.array([quad(lambda t:2*t*math.log(lo+(hi-lo)*t*t),0.,1.,epsabs=1e-11)[0]for lo,hi in ((Pi,Ps),(0.,Pi))]);zm=np.array([scale[0]*(math.log(Ps)-meanLog[0]),z+scale[1]*(math.log(Pi)-meanLog[1])]);E=h-R*n*T+G*m*zm
 X=np.stack((c/n,gam*i/n),axis=1);mix=np.sum(np.where(X>0,X*np.log(np.maximum(X,1e-300)),0),axis=1)
 SA=CP*(c+i)*np.log(T)-R*n*(meanLog+mix)
 for j in range(2):
  if f[j]>0:SA[j]+=f[j]*sice(T[j])
 S=float(SA.sum()+C*math.log(Tg)+(M*sice(Tg)if M else 0.))
 return dict(A=A,U=U,M=M,m=m,T=T,Tg=Tg,r=r,Ps=Ps,Pi=Pi,z=z,E=E,S=S,SA=float(SA.sum()),contrast=(scale[0]-scale[1])/max(scale),book=np.array([sum(c+f)+M,sum(i),sum(E)+U]))

def check_contact(row,end,C,st=None):
 global count
 a=decode(row,C);b=decode(end,C);A=a['A'];B=b['A'];
 audit('ground invariant',[a['U']-b['U'],a['M']-b['M']],0.)
 audit('layer mass',[a['m']-b['m']],2e-10);audit('species sum',A[:,:3].sum(0)-B[:,:3].sum(0),2e-10);audit('Ps Pi',[a['Ps']-b['Ps'],a['Pi']-b['Pi']],2e-9)
 audit('whole physical energy',a['book'][2]-b['book'][2],3e-6)
 audit('whole entropy loss',min(0.,b['S']-a['S']),2e-7)
 if st is not None:
  audit('reported dS',b['S']-a['S']-st['dS'],2e-7)
  audit('reported post contrast',b['contrast']-st['contrastAfter'],1e-12)
 if a['contrast']<=x.TOL:
  eq('stable identity',row,end);return a,b
 if st is not None and st['status']!='pass':eq('fail closed identity',row,end);return a,b
 audit('post density positive',max(0.,b['contrast']),3e-13)
 if np.all(A[:,2]==0):
  B0,meta=q.m.adjust(A[:,[0,1,3]][None],gam,tol=x.TOL);eq('Q105 dry exact',B[:,[0,1,3]],B0[0]);eq('Q105 no solid',B[:,2],A[:,2]);return a,b
 W=a['Pi']*(b['z']-a['z']);dh=B[:,3]-A[:,3];de=b['E']-a['E'];audit('physical interface work',de-dh-np.array([-W,W]),3e-6)
 if st is not None:
  audit('reported interface work',W-st['workJm2'],3e-6)
  if st['mode']=='heat':
   eq('heat species',B[:,:3],A[:,:3]);assert b['T'][0]+1e-9>=b['T'][1] and a['T'][0]>a['T'][1] and st['heatJm2']>=0
   audit('heat exact amount',dh[1]-st['heatJm2'],1e-7);count+=3
   # Independent scalar density-neutral solution along same fixed masses.
   def dsol(Q):return a['r'][0]*tt(A[0,3]-Q,*A[0,:3])-a['r'][1]*tt(A[1,3]+Q,*A[1,:3])
   root=brentq(dsol,0.,st['heatJm2']*1.00001+1e-8,xtol=1e-8);audit('heat scalar root',root-st['heatJm2'],1e-5)
  elif st['mode']=='packet':
   a0=st['packetKgM2'];pack=A*(a0/a['m'])[:,None];audit('equal donor packet',pack-np.array(st['packet']),2e-8)
   audit('packet shared change',B-(A-pack+pack[::-1]),2e-7)
   # Explicit packet enthalpy by donor temperatures; latent enthalpy never omitted.
   gh=pack[:,:2].sum(1)*CP*(a['T']-TR);ss=pack[:,2]*CP*(a['T']-TR);lat=np.array([-pack[j,2]*q.latent(a['T'][j]) if pack[j,2]>0 else 0 for j in range(2)])
   audit('packet independent gas H',gh-st['packetGasH'],2e-6);audit('packet independent solid sensible',ss-st['packetSolidSensible'],2e-6);audit('packet independent latent',lat-st['packetSolidLatent'],2e-6)
   audit('packet energy sum',gh+ss+lat-pack[:,3],2e-6)
 # Independent numerical dS/dλ and monotonic path for mixed heat or packet.
 d=B-A;prev=None;prevder=None
 for f in np.linspace(0,1,17):
  z=decode(row+f*(end-row),C)
  if prev is not None:audit('sample entropy loss',min(0,z['SA']-prev),2e-7)
  prev=z['SA'];ana=x.derivative(z['A'],d)
  if prevder is not None:audit('sample derivative rise',max(0.,ana-prevder),2e-6)
  prevder=ana
  if .0001<f<.9999:
   h=1e-4;ds=(decode(row+(f+h)*(end-row),C)['SA']-decode(row+(f-h)*(end-row),C)['SA'])/(2*h)
   audit('entropy derivative quadrature',ds-ana,2e-5)
 return a,b

def synthetic():
 # Counterexample: transferring particles to hot donor-gas layer requires
 # unsupported solid caloric range. The complete contact does NOT invent
 # an extrapolation or alter source, even though its loaded density is inverted.
 A=np.array([[80.,1.,0.,81*q.hg(300.)],[40.,1.,5.,q.H(150.,41.,5.)]])
 U=100000*(150.-TR);M=0.;C=100000.;assert x.contrast(A)>x.TOL
 B,s=x.adjust(A,U,M,C);assert s['status']=='fail closed';eq('hot solid guard',A,B)
 # Malformed donor and thermal domain must reject without mutating input.
 for a in [np.array([[-1.,1.,0.,0.],[40.,1.,0.,41*q.hg(150.)]]),np.array([[10.,0.,1.,q.H(210.,10.,1.)],[10.,1.,0.,0.]])]:
  b=a.copy()
  try:x.adjust(a,U,M,C);raise AssertionError('guard missing')
  except ValueError:eq('invalid input untouched',a,b)
 return s

def main():
 global count
 end=json.loads((P/'endpoints.json').read_text());D=P.parent;rr=json.loads((D/'Q-117/results.json').read_text())
 with np.load(P/'endpoints.npz',allow_pickle=False) as archive:
  assert len(end)==157 and len(archive.files)==157
  for r in end:
   s=archive[str(r['id'])];actual=rr['cases'][r['id']];assert actual['status']=='pass'
   with np.load(D/'Q-117'/f"case-{r['case']}.npz",allow_pickle=False) as a:eq('actual archived endpoint',s[0],a[r['config']+'_states'][-1])
   check_contact(*s,r['C'],r)
 # Every feedback contact independently checks mass/energy/entropy and post
 # stability; actual Q117 step sampled via independent deterministic replay.
 f=json.loads((P/'feedback.json').read_text())['rows'];rawCount=0;seen=set()
 sel,base,lower=q.select();used={(j,i)for _,_,j,i in sel};holdouts=[r for r in f if r['group']=='disjoint actual Q105'];new={(r['j'],r['i'])for r in holdouts};assert len(new)==24 and not new&used;count+=1
 for r in holdouts:
  j,i=r['j'],r['i'];b=base[j,i];l=lower[j,i];assert (b>1 if r['category']=='mean' else 0<b<=1 if r['category']=='base' else b<=0 and l<=0);count+=1
 for tag in ('end','new'):
  with np.load(P/f'feedback-{tag}.npz',allow_pickle=False) as archive:
   for r in f:
    if not r['key'].startswith(tag):continue
    C=r['C'];key=r['key'];seen.add(key)
    for tag2,sk in [('adj','adjusted'),('raw','unadjusted')]:
     d={k:archive[f'{key}_{tag2}_{k}']for k in ('input','state','pre','post','q117')};meta=r[sk];initial=decode(d['input'],C);rawCount+=len(d['state'])+len(d['pre'])
     if tag2=='adj':check_contact(d['input'],d['state'][0],C)
     else:eq('no-contact initial',d['input'],d['state'][0])
     if r['group']=='disjoint actual Q105':eq('heldout actual source',d['input'],q.vec(*q.actual(r['j'],r['i'])[:3]))
     else:
      with np.load(P/'endpoints.npz')as en:eq('feedback actual source',d['input'],en[str(r['id'])][0])
     assert len(d['state'])==meta['steps']+1 and len(d['post'])==meta['steps'];count+=2
     assert len(d['pre'])>=len(d['post']) and len(d['pre'])-len(d['post'])<=1
     for j,(a,b) in enumerate(zip(d['pre'],d['post'])):
      if tag2=='adj':
       v,w=check_contact(a,b,C)
      else:eq('no-contact identity',a,b);v=decode(a,C);w=v
      eq('raw state continuity',b,d['state'][j+1]);v0=decode(d['state'][j],C)
      audit('step physical E',v0['book'][2]-v['book'][2],3e-6);audit('step C NC',v0['book'][:2]-v['book'][:2],1e-9);audit('step full entropy loss',min(0.,v['S']-v0['S']),3e-7)
      # Independently re-run actual first/last stage as hash-free determinism check.
      if j==0 or j==len(d['pre'])-1:
       A,U,M=x.unpack(d['state'][j]);aa,uu,mm,st=q.step(A,U,M,C,meta['dt'],**r['controls']);eq('actual Q117 stage replay',q.vec(aa,uu,mm),a)
     v=decode(d['state'][-1],C);audit('feedback final ledger',v['book']-initial['book'],3e-6);audit('feedback report contrast',v['contrast']-meta['finalContrast'],1e-12);audit('feedback report entropy',v['S']-initial['S']-meta['dS'],3e-7)
 assert len(seen)==103;count+=1
 syn=synthetic();cp=q.CP-q.m.q70.derivatives(np.linspace(85,200,1001))[1];assert np.min(cp)>0;count+=1
 # Validate source hash manifest independently before publishing.
 sources=json.loads((P/'sources.json').read_text());root=P.parents[2]
 for name,digest in sources.items():assert x.sha(root/name)==digest;count+=1
 result=dict(sourceCount=len(sources),checks=count,endpointCount=len(end),feedbackCases=len(seen),rawStates=rawCount,max=worst,solidCpMin=float(cp.min()),solidCpMax=float(cp.max()),unsupportedHotSolid=syn,sourceSha=x.sha(P/'model.py'),endpointSha=x.sha(P/'endpoints.npz'),feedbackSha={k:x.sha(P/f'feedback-{k}.npz')for k in ('end','new')})
 (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(result)
if __name__=='__main__':main()
