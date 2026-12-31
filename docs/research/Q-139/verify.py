"""Independent scalar ledger, source crosschecks and fail-closed negatives."""
import hashlib,json,math
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
R=json.loads((P/'results.json').read_text());count=0;worst=0.
def ck(x):
 global count
 a=np.asarray(x);count+=a.size;assert np.all(a)
def close(a,b,tol=3e-13,scale=1):
 global worst
 a,b=np.asarray(a),np.asarray(b);r=np.abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst=max(worst,float(r.max(initial=0)));ck(r<=tol)
def ph(n,I):
 out=n.copy()
 for i in range(len(n)):
  for k in range(2):
   total=math.fsum(n[i,k]);out[i,k]=[0,total] if I[i,k]>1e-12 else [total,0]
 return out
for c in R['cases']:
 prev=None;source=np.load(D/c['source']);Fsum=0;Ssum=0;mixsum=0;fallsum=0;settlesum=0;TOA=0;terrain=0
 for file in c['files']:
  p=P/file['name'];ck(hashlib.sha256(p.read_bytes()).hexdigest()==file['sha256']);ck(p.stat().st_size==file['bytes']<=800000);x=np.load(p)
  n0=x['n0'];g0=x['g0'];A=x['area'];I=x['ice'];mass=x['mass'];dt=x['record'][0];lr=x['edges'].astype(int)
  if prev is not None:ck(n0==prev[0]);ck(g0==prev[1])
  n=ph(n0,I[0]);close(n,x['opening']);close(n[:,:,1]-n0[:,:,1],x['phase'][0],scale=1e10)
  p=n.copy()
  for i in range(len(n)):
   frac0=x['mixMass'][i]/mass[0,i,0];frac1=x['mixMass'][i]/mass[0,i,1]
   for j in range(2):
    d=n[i,0,j]*frac0-n[i,1,j]*frac1
    close(d,x['mixN'][i,j],scale=1e10);p[i,0,j]-=d;p[i,1,j]+=d
  n=ph(p,I[1]);close(n,x['mixed'],scale=1e10);close(n[:,:,1]-p[:,:,1],x['phase'][1],scale=1e10)
  g=g0.copy()
  for t,key,idx in [(1,'fall',1),(3,'settle',0)]:
   if t==3:
    p=n.copy();n=ph(n,I[3]);close(n,x['heated'],scale=1e10);close(n[:,:,1]-p[:,:,1],x['phase'][3],scale=1e10)
   p=n.copy()
   for i in range(len(n)):
    f=x[key+'Mass'][i];ice=I[t,i,idx];ck(f>=0 and f<=ice+1e-10)
    take=n[i,idx,1]*min(1,f/ice) if ice>0 else 0
    close(take,x[key+'N'][i],scale=1e10);p[i,idx,1]-=take
    if key=='fall':p[i,0,1]+=take
    else:g[i]+=take
   n=ph(p,I[t+1]);close(n,x['fallen' if t==1 else 'local'],scale=1e10);close(n[:,:,1]-p[:,:,1],x['phase'][2 if t==1 else 4],scale=1e10)
  # Recompute every edge donor and directed cell update independently.
  p=n.copy();loss=np.zeros_like(n)
  for ei,(l,r) in enumerate(lr):
   for j in range(2):
    F=x['F'][ei,j];don=l if F>=0 else r
    for b in range(2):
     v=F*n[don,j,b]/mass[4,don,j];close(v,x['numberFace'][ei,j,b],scale=1e15)
     p[l,j,b]-=dt*v/A[l];p[r,j,b]+=dt*v/A[r];loss[don,j,b]+=dt*abs(v)/A[don]
  ck(loss<=n*(1+1e-12));close(p,x['advected'],scale=1e10)
  n=ph(p,I[5]);close(n,x['n1'],scale=1e10);close(g,x['g1'],scale=1e10);close(n[:,:,1]-p[:,:,1],x['phase'][5],scale=1e10);ck(x['n1']>=0);ck(x['g1']>=g0)
  for i in range(len(n)):
   for j in range(2):
    valid=(I[5,i,j]>1e-12 and n[i,j,1]>0);ck(x['unassigned'][i,j]==(I[5,i,j]>1e-12 and not valid))
    v=I[5,i,j]/n[i,j,1] if valid else 0;r=(3*v/(4*math.pi*917)+(1e-7)**3)**(1/3) if valid else 0
    close(v,x['iceMassPerParticle'][i,j],scale=1e-20);close(r,x['radius'][i,j],scale=1e-10)
  total=lambda N,G:np.sum(A.astype(np.longdouble)*(N.sum((1,2),dtype=np.longdouble)+G),dtype=np.longdouble)
  close(total(n0,g0),total(x['n1'],x['g1']),tol=2e-15)
  prev=x['n1'],x['g1'];Fsum=Fsum+dt*x['F'];mixsum=mixsum+x['mixMass'];fallsum=fallsum+x['fallMass'];settlesum=settlesum+x['settleMass']
  if 'q' in x.files:
   Ssum=Ssum+dt*x['FX'];TOA=TOA+np.sum(A.astype(np.longdouble)*(x['ASR']-x['OLR']));terrain+=np.sum(dt*x['St'].astype(np.longdouble))
   ck(x['C']>=0);close(x['C'].sum(-1),x['q'][:,:,0]-x['q'][:,:,5],tol=1e-12)
  if c['mode']=='zero':ck(x['n1']==0);ck(x['g1']==0)
 if c['name']=='fixed':
  close(x['F'],source['h_F']);close(x['mixMass'],source['mixMass']);close(x['fallMass'],source['fallMass']);close(x['settleMass'],source['ice_settled'])
  close(x['ice'][0],source['pre_species'][:,:,2],scale=1e-10);close(x['ice'][-1],source['post_species'][:,:,2],scale=1e-10)
 else:
  close(Fsum,source['I_h_F'],tol=5e-9,scale=1e8);close(Ssum,source['I_h_FX'],tol=5e-9,scale=1e8)
  close(x['q'],source['final_q'],tol=1e-9,scale=1);close(x['C'],source['final_C'],tol=1e-12);close(x['s'],source['final_s'],tol=1e-9)
  # Physical book uses independent longdouble totals from actual archived Q133
  # pre/post and exact transported dry/W state parity; no dust mass added.
  C=x['C'];s=x['s'];q=x['q'];dry=np.sum(A[:,None,None].astype(np.longdouble)*C,axis=(0,1));dry0=np.sum(A[:,None,None].astype(np.longdouble)*source['initial_C'],axis=(0,1));close(dry,dry0,tol=1e-14)
  water=np.sum(A.astype(np.longdouble)*(q[:,:,5].sum(1)+s[:,0]));water0=np.sum(A.astype(np.longdouble)*(source['initial_q'][:,:,5].sum(1)+source['initial_s'][:,0]));close(water,water0,tol=1e-14)
  book0=A.astype(np.longdouble)@source['initial_book'];book1=A.astype(np.longdouble)@source['final_book'];close(book1[-2]-book0[-2],TOA,tol=1e-11,scale=1e18);close(book1[-1]-book0[-1],terrain,tol=1e-8,scale=1e21)
from model import advance,validate,q121,MD
q=np.load(D/'Q-133/case-2.npz')['initial_q'];m=q121.q109.m;n=np.zeros(q.shape[:2]+(2,));g=np.zeros(len(q));zero=np.zeros(len(q));F=np.zeros((len(m.l),2));neg=[]
def reject(fun,why):
 try:fun()
 except ValueError as e:assert why in str(e);neg.append(str(e))
 else:raise AssertionError(why)
n[0,0,0]=q[0,0,0]/MD*.001;reject(lambda:validate(n,g,q),'1 ppm');n[:]=0;n[0,0,0]=-1;reject(lambda:validate(n,g,q),'nonnegative');n[:]=0;n[0,0,0]=1e8
# Real donor index chosen from first face, force aggregate loss > donor.
i=m.l[0];n[:]=0;n[i,0,0]=1e8;F[0,0]=m.area[i]*q[i,0,0]*2
reject(lambda:advance(n,g,[q]*6,m,1,zero,zero,zero,F),'overdraw')
out=dict(assertions=count,maxScaledDifference=worst,rejections=neg);(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
