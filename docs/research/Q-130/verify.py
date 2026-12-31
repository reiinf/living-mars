"""Independent actual scalar and archived replay; Green source and finite state budgets."""
from pathlib import Path
import hashlib,math,json,numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
import model as m,run as r
P=Path(__file__).resolve().parent;D=P.parent;count=0;worst={}
def ck(v,name):
 global count
 assert v,name;count+=1

def err(a,b,tol,k):
 z=float(np.max(abs(np.asarray(a)-np.asarray(b)),initial=0));worst[k]=max(worst.get(k,0.),z);ck(z<=tol,(k,z,tol))
def exact(a,b,k):ck(r.bits(a,b),k)

def budget(q,s,z):
 L=np.longdouble;d=L(q[:,0]-q[:,5]).sum();w=L(q[:,5]).sum()+L(s[0]);E=L(q[:,4]).sum()+L(s[1])+L(s[2])+L('3.71')*L(z)*(d+w)
 return np.array([d,w,E],dtype=L)

def scalar_delta(t,w,g0):return t*(1-w*g0*g0),w*(1-g0*g0)/(1-w*g0*g0),g0/(1+g0)
def independent_rt(t,w,g,f):
 A=(2-w*(1+g))*f/2;B=w*(1-g)*f/2;k=math.sqrt(max(0,(A+B)*(A-B)))
 if t==0:return 0.,1.
 if k<1e-15:return B*t/(1+A*t),1/(1+A*t)
 rl=B/(A+k);v=math.exp(-k*t);den=1-rl*rl*v*v
 return rl*(1-v*v)/den,(1-rl*rl)*v/den

def green(t0,w0,g0,mu):
 # Independent direct first-scatter integral over optical slant, escape
 # through two analytic diffuse sub-slabs (no scipy expm/doubling).
 t,w,g=scalar_delta(t0,w0,g0);r0,tr=independent_rt(t,w,g,math.sqrt(3));bup=(1-math.sqrt(3)*g*mu)/2;bdn=1-bup
 def src(l,up):
  x=mu*l;ru,tu=independent_rt(x,w,g,math.sqrt(3));rl,tl=independent_rt(max(0,t-x),w,g,math.sqrt(3));de=1-ru*rl;dd=(bdn+ru*bup)/de;uu=(bup+rl*bdn)/de
  return w*math.exp(-l)*(tu*uu if up else tl*dd)
 lim=min(80.,t/mu);su,sd=[quad(lambda x:src(x,u),0,lim,epsabs=2e-13,epsrel=2e-12,limit=250)[0] if lim else 0 for u in (True,False)]
 return np.array([r0,tr,su,sd,math.exp(-t/mu)])

def network(R,T,su,sd,groundE,alb):
 # Independent full 6-by-6 boundary equations, rather than adding.
 A=np.zeros((6,6));b=np.zeros(6);A[0,2]=1;A[1,0]=1;A[1,1]=-T[0];A[1,3]=-R[0];b[1]=sd[0];A[2,1]=1;A[2,2]=-T[1];A[2,4]=-R[1];b[2]=sd[1];A[3,3]=1;A[3,0]=-alb;b[3]=groundE;A[4,4]=1;A[4,3]=-T[0];A[4,1]=-R[0];b[4]=su[0];A[5,5]=1;A[5,4]=-T[1];A[5,2]=-R[1];b[5]=su[1];x=np.linalg.solve(A,b);return x[3:],x[:3]

def verify_band(diag,i,k):
 ext=diag['lwgt'][i,:,k]+diag['lwce'][i,:,k];cs=diag['lwcs'][i,:,k];w=np.divide(cs,ext,out=np.zeros(2),where=ext>0);ga=m.OP[k,2]/m.OP[k,1] if m.OP[k,1]>0 else 0.
 a=np.array([independent_rt(*scalar_delta(t,ww,ga),1.66)for t,ww in zip(ext,w)]);R,T=a.T;em=1-R-T;B=diag['lwB'][i,:,k];U,Dn=network(R,T,em*B[1:],em*B[1:],.96*B[0],.04);err(U,diag['lwU'][i,:,k],1e-9,'independent LW U');err(Dn,diag['lwD'][i,:,k],1e-9,'independent LW D')

def verify_gas(T,q,gt):
 dry=q[:,0]-q[:,5];v=q[:,6];Px=m.g*q[:,0].sum();Pi=m.g*q[1,0];mid=np.array([(Px+Pi)/2,Pi/2])/100.;x=m.Q.XC*m.P0.R*dry/(m.P0.R*dry+m.P0.Rv*v);pr=mid*(.75+.25*x)/(.95+.05*.75)
 k=10**RegularGridInterpolator((m.q89.TT,np.log(m.q89.PP)),m.q89.K)(np.column_stack((T,np.log(pr))));expected=np.column_stack(((m.Q.XC*dry*6.02214076e23/m.Q.MM/10000)[:,None]*k,np.zeros((2,len(m.base.q119.OUT)+1))))
 err(gt,expected,1e-6,'independent gas k-rank')

def expect_same(base,candidate,name):
 try:base()
 except (ValueError,ArithmeticError,AssertionError) as e:ex=type(e);msg=str(e)
 else:raise AssertionError(('original did not reject',name))
 try:candidate()
 except (ValueError,ArithmeticError,AssertionError) as e:ck(type(e)==ex and str(e)==msg,('same guard',name,msg,str(e)))
 else:raise AssertionError(('batch did not reject',name))

def main():
 report=json.loads((P/'results.json').read_text());q125=json.loads((D/'Q-125/results.json').read_text())
 for f,h in report['sourceSHA'].items():ck(r.sha((D/f).read_bytes())==h,'source hash')
 for name,v in report['actual'].items():
  a,src,meta=r.load_actual(name);q,s,z,S,mu,alb=a;ck(src==v['sources'],'actual source archive identity')
  for mode,rec in v['modes'].items():
   opts=r.MODES[mode];y=m.heat(*a,30.,**opts);b=m.scalar_heat(*a,30.,**opts);ch=r.chunked_heat(*a,dt=30.,chunk=64,**opts);ck(r.hashes(r.flat(y))==rec['fullHashes'] and r.hashes(r.flat(b))==rec['fullHashes'] and r.hashes(r.flat(ch))==rec['fullHashes'],'all fields exact actual replay')
   d=rec['archive'];p=P/d['name'];ck(p.stat().st_size==d['size'] and d['size']<800000 and r.sha(p.read_bytes())==d['sha256'],'archive file hash')
   with np.load(p,allow_pickle=False) as f:
    ck(r.hashes({k:f[k] for k in f.files})==d['arrays'],'archive field hashes');ids=f['sample'].astype(int)
    for key,vv in dict(q0=q,s0=s,z=z,S=S,mu=mu,alb=alb,r=y[0],ss=y[1],**y[2],**{k:v0[ids]for k,v0 in y[3].items()}).items():exact(f[key],np.asarray(vv,dtype='<f8'),('raw',name,mode,key))
   F=y[2];X=y[3]
   for i in range(len(q)):
    diff=budget(y[0][i],y[1][i],z[i])-budget(q[i],s[i],z[i]);diff[2]-=30.*(F['ASR'][i]-F['OLR'][i]);err(diff[:2],0.,1e-8,'finite mass');err(diff[2],0.,1e-3,'finite energy')
    exact(q[i,:,1:4],y[0][i,:,1:4],'no momentum injection');exact(q[i,:,5],y[0][i,:,5],'no water injection');exact(q[i,:,0],y[0][i,:,0],'no total mass injection')
   for i in ids:
    if i<0:raise ValueError('bad sample')
    verify_gas(F['T'][i],q[i],X['lwgt'][i])
    for k in (0,1,100,200,232,238):verify_band(X,int(i),k)
    if S[i]>0:
     tau=F['tau'][i] if opts['sw_active'] else np.zeros(2);coef=np.array([green(t,.98,.8,mu[i])for t in tau]);err(coef,X['swcoeff'][i],5e-10,'independent SW Green')
     R,T,su,sd,d0=coef.T;J=np.array([S[i]*d0[1]*d0[0],S[i]*d0[1],S[i]]);U,Dn=network(R,T,su*J[1:],sd*J[1:],alb[i]*J[0],alb[i]);err(U,X['swU'][i],1e-8,'independent SW U');err(Dn,X['swD'][i],1e-8,'independent SW D')
    else:err(X['swU'][i],0,0,'night optical zero')
   if name=='archive22':
    for i,c in enumerate(meta):
     with np.load(D/'Q-125'/c['archive']['name'],allow_pickle=False) as f:
      for key,vv in r.flat(y).items():exact(f[mode+'_'+key],np.asarray(vv[i:i+1] if key=='s' else vv[i],dtype='<f8'),'original Q125 raw parity')
  if name=='archive22':
   rr,ss,*_=m.heat(*a,15.,**r.MODES['both']);end=m.heat(rr,ss,*a[2:],15.,**r.MODES['both'])
   for i,c in enumerate(meta):
    with np.load(D/'Q-125'/c['archive']['name'],allow_pickle=False) as f:exact(f['half_q'],end[0][i],'Q125 half step q');exact(f['half_s'],end[1][i:i+1],'Q125 half step surface')
  if name=='sphere_dry':
   mesh,*_=m.Q.inputs();rec=meta['forcing'];qr,sr,led,flow=m.base.q114.heat(q,s,z,mesh,rec,m.base.q114.OMEGA,True);rr,ss,F,_=m.heat(*a,30.,**r.MODES['both']);err(rr,qr,5e-6,'actual Q114 dry q parity');err(ss,sr,5e-6,'actual Q114 dry surface');err(F['ASR']*30.,flow['ASR'],1e-8,'actual Q114 dry ASR');err(F['OLR']*30.,flow['OLR'],1e-8,'actual Q114 dry OLR')
 for name,v in report['timings'].items():
  for k,rows in v['measurements'].items():
   ck(len(rows)==3,'triplicate')
   for f in ('cpu','wall'):ck(min(x[f]for x in rows)>0,'positive timing');err(np.median([x[f]for x in rows]),v['medians'][k][f],1e-15,'median')
  for k in ('batch','chunk'):err(v['medians']['batch' if k=='batch' else 'chunk64']['cpu']/v['medians']['scalar']['cpu'],v[k+'Ratio'],1e-15,'ratio')
 # Entire Q125 SW-only source set, including Q108 without invented thermal surface.
 rows=q125['rows'];S=np.array([x['S'] for x in rows]);mu=np.array([x['mu'] for x in rows]);alb=np.array([x['alb'] for x in rows]);tau=np.array([x['tau'] for x in rows]);out=m.sw(S,mu,alb,tau,True)
 for i,x in enumerate(rows):
  b=m.base.sw(S[i],mu[i],alb[i],tau[i],True);exact(np.r_[out[0][i],out[1][i],out[2][i]],np.array(x['SW']),'all archived 115 SW');exact(np.r_[out[0][i],out[1][i],out[2][i]],np.r_[b[0],b[1],b[2]],'scalar SW')
  for k,v in out[3].items():exact(v[i],b[3][k],'all archived interface SW')
 # 40 original analytic cases + new random optical depths/angles.
 old=json.loads((D/'Q-125/verification.json').read_text())['analyticCases'];X=np.array([[a['tau'],a['omega'],a['g'],a['mu']]for a in old]);e=np.array([a['coeff']for a in old]);exact(m.sw_slab(*X.T),e,'all original analytical slab coefficients')
 rng=np.random.default_rng(130);n=96;X=np.column_stack((10**rng.uniform(-8,5,n),rng.uniform(0,1,n),rng.uniform(0,.96,n),rng.uniform(.02,1,n)));batch=m.sw_slab(*X.T);scalar=np.array([m.base.sw_slab(*a)for a in X]);exact(batch,scalar,'heldout random slab bit parity')
 for x,b in zip(X[::4],batch[::4]):err(b,green(*x),5e-10,'heldout independent Green')
 # Split/adding and pure conservative/absorption checks on batch.
 for w,g0,muu in ((0.,.8,.12),(1.,.8,.73),(.98,.8,.41)):
  t=np.array([0.,1e-10,.15,20.,2223.,1e5]);a=m.sw_slab(t,w,g0,muu)
  if w==0:err(a[:,1],np.exp(-math.sqrt(3)*t),1e-10,'pure absorption')
  if w==1:err(a[:,0]+a[:,1],1.,1e-10,'pure conservative')
  x=m.sw(np.full(len(t),320.),np.full(len(t),muu),np.full(len(t),.27),np.column_stack((np.zeros(len(t)),t)),True,w,g0);y=m.sw(np.full(len(t),320.),np.full(len(t),muu),np.full(len(t),.27),np.column_stack((t/2,t/2)),True,w,g0);err(np.column_stack((x[0],x[1].sum(1),x[2])),np.column_stack((y[0],y[1].sum(1),y[2])),5e-8,'slab split invariant')
 # All original guards remain: actual invalid input controls not physics.
 for j,x in enumerate(((-1.,.98,.8,.4),(.1,1.1,.8,.4),(.1,.98,1.,.4),(.1,.98,.8,0.),(.1,.98,.8,1.01),(np.nan,.98,.8,.4),(1e14,.98,.8,.4))):
  expect_same(lambda:m.base.sw_slab(*x),lambda:m.sw_slab(*x),('slab',j))
 expect_same(lambda:m.base.sw_slab(1.,.98,.95,1.,scaled=False),lambda:m.sw_slab(1.,.98,.95,1.,scaled=False),'unscaled direct support')
 for j,x in enumerate(((-1.,.2,.3,[1.,1.]),(1.,0.,.3,[1.,1.]),(1.,.2,1.1,[1.,1.]),(1.,.2,.3,[-1.,1.]),(1.,.2,.3,[np.nan,1.]),(1.,1.0000000000005,.3,[1.,1.]))):
  expect_same(lambda:m.base.sw(*x,True),lambda:m.sw(np.array([x[0]]),np.array([x[1]]),np.array([x[2]]),np.array([x[3]]),True),('SW',j))
 # Night ignores optics exactly as scalar; no unintended new night guard.
 b=m.base.sw(0.,0.,.3,[np.nan,-1.],True);o=m.sw(np.array([0.]),np.array([0.]),np.array([.3]),np.array([[np.nan,-1.]]),True)
 for i in range(3):exact(np.asarray(b[i]),o[i][0],'night ignores unused tau')
 a,_,_=r.load_actual('archive22');qq,ss,zz,SS,mm,aa=(x[0:1].copy()for x in a);_,g0=m.base.q114.q108.geometry(qq,zz);T=g0['T'];Ts=m.Q.col.ground.surface_decode(ss,m.P0,m.Q.CS,m.Q.CD)[0]
 for mode in ('liquid','negative_ice','trace','pressure','T'):
  q0=qq.copy();t=T.copy()
  if mode=='liquid':q0[0,1,7]=.0001
  elif mode=='negative_ice':q0[0,0,6]=q0[0,0,5]+.05
  elif mode=='trace':q0[0,0,5]=q0[0,0,0]*.1
  elif mode=='pressure':q0[0,:,0]*=100.
  else:t[0,0]=999.
  expect_same(lambda:m.base.lw(float(Ts[0]),t[0],q0[0],True),lambda:m.lw(Ts,t,q0,True),mode)
 # Two-row heterogeneity: one invalid day cannot be silently ignored.
 x=np.r_[SS,SS];x[1]=-1.;y=np.r_[mm,mm];al=np.r_[aa,aa];tt=np.array([[1.,2.],[1.,2.]])
 expect_same(lambda:m.base.sw(x[1],y[1],al[1],tt[1],True),lambda:m.sw(x,y,al,tt,True),'mixed invalid row')
 # Nonfinite conserved state and invalid surface stock same original guard.
 for mode in ('nonfinite','surface'):
  q0=qq.copy();s0=ss.copy()
  if mode=='nonfinite':q0[0,0,4]=np.nan
  else:s0[0,0]=-1.
  expect_same(lambda:m.base.heat(q0[0],s0,float(zz[0]),float(SS[0]),float(mm[0]),float(aa[0]),30.,sw_active=True,lw_active=True),lambda:m.heat(q0,s0,zz,SS,mm,aa,30.,sw_active=True,lw_active=True),mode)
 out=dict(checks=count,maxResiduals=worst,scalarExact=True,archivedSWRows=len(rows),analyticRows=len(old),heldoutRandomRows=n,guardCount=7+1+6+5+1+2,sourceSha={q:r.sha((D/q).read_bytes())for q in ('Q-125/results.json','Q-125/verification.json','Q-125/model.py')})
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(count,worst,flush=True)
if __name__=='__main__':main()
