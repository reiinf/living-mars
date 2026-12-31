"""Independent archived radiation/budget checks, actual source replay, new unfit guards.
Uses separate iterative SW diffuse oracle and independently interpolated gas tables.
"""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import model as m
P=Path(__file__).resolve().parent;N=0
Q=m.q101;SIG=m.SIG;LD=np.longdouble

def check(a,msg):
 global N;N+=1
 if not a:raise AssertionError(msg)

def inventory(q,s,z):
 # Total layer +/-Pi*h cancels; no second potential or latent energy term.
 d=np.sum(q[:,0]-q[:,5],dtype=LD);w=np.sum(q[:,5],dtype=LD)+s[0,0];H=np.sum(q[:,4],dtype=LD)+s[0,1]+s[0,2]+LD('3.71')*LD(z)*(d+w)
 return np.array([d,w,H],dtype=LD)

def independently_LW(q,T,Ts,ice,on):
 # Scalar independently interpolated k by SciPy, not model's vectorized routine.
 D=q[:,0]-q[:,5];V=q[:,6];Px=Q.p.g*q[:,0].sum();Pi=Q.p.g*q[1,0];mid=np.array([(Px+Pi)/2,Pi/2])/100.;x=Q.XC*Q.p.R*D/(Q.p.R*D+Q.p.Rv*V);pr=mid*(.75+.25*x)/(.95+.05*.75)
 interpolator=RegularGridInterpolator((m.q89.TT,np.log(m.q89.PP)),m.q89.K);cross=10**interpolator(np.column_stack((T,np.log(pr))));gt=np.column_stack(((Q.XC*D*6.02214076e23/Q.MM/10000)[:,None]*cross,np.zeros((2,len(m.OUT)+1))))
 # Replicate band overlap using integration interval cut points from primary table, not model function.
 def coeff(b):
  a,b0=b['lo'],b['hi'];cuts=sorted({a,b0,*(v for v in (100.,500.,10000/11.6,2000.) if a<v<b0) });q=0.
  for l,h in zip(cuts[:-1],cuts[1:]):
   lam=10000/(.5*(l+h)) if l+h>0 else math.inf
   k=(1.313*.516 if 5<=lam<11.6 else 1.691*.484 if 11.6<=lam<20 else .372*.563 if 20<=lam<100 else 0.);q+=(h-l)*k
  return q/(b0-a)
 c=np.array([0. if j==-1 else coeff(m.q89.bands[j]) for j in m.GROUP]);ct=(3*ice[:,None]*c/(4*917*4e-6)) if on else np.zeros_like(gt)
 # Scalar unit group transfer. Thermal source per layer identical temperature for dry gas and ice.
 B=m.planck_full(np.r_[Ts,T]);u=[];dn=[]
 for b in range(gt.shape[1]):
  a=np.exp(-1.66*(gt[:,b]+ct[:,b]));d2=0.;d1=(1-a[1])*B[2,b];d0=a[0]*d1+(1-a[0])*B[1,b];u0=.96*B[0,b]+.04*d0;u1=a[0]*u0+(1-a[0])*B[1,b];u2=a[1]*u1+(1-a[1])*B[2,b];u.append([u0,u1,u2]);dn.append([d0,d1,d2])
 return gt,ct,np.asarray(u).T,np.asarray(dn).T

def independently_SW(S,mu,alb,tau,on):
 # Separate iterative fixed-point radiosity: direct photons scattered into up/down diffuse; repeated reflection solved as convergent series.
 tau=tau if on else np.zeros(2);direct=np.zeros(3);direct[2]=S;up=np.zeros(2);down=np.zeros(2);absorb=np.zeros(2)
 if S>0:
  for j in (1,0):
   direct[j]=direct[j+1]*math.exp(-tau[j]/mu);loss=direct[j+1]-direct[j];absorb[j]=.02*loss;up[j]=.098*loss;down[j]=.882*loss
 e=1-np.exp(-1.66*tau);a=.02*e;r=.098*e;t=1-r-a
 U=np.zeros(3);D=np.zeros(3)
 for i in range(120):
  U0=U.copy();D0=D.copy();D[2]=0.;D[1]=r[1]*U[1]+down[1];D[0]=t[0]*D[1]+r[0]*U[0]+down[0];U[0]=alb*(D[0]+direct[0]);U[1]=t[0]*U[0]+r[0]*D[1]+up[0];U[2]=t[1]*U[1]+up[1]
  if max(np.max(abs(U-U0)),np.max(abs(D-D0)))<1e-13:break
 else:raise AssertionError('radiosity did not converge')
 absorption=absorb+a*(D[1:]+U[:2]);effective=(1-alb)*(D[0]+direct[0]);check(abs(S-effective-sum(absorption)-U[2])<1e-10,'independent SW budget')
 return direct,D,U,absorption,effective

def main():
 results=json.loads((P/'results.json').read_text());errs={'LWgasRelative':0.,'LWcloudTau':0.,'LWinterfaceWm2':0.,'SWinterfaceWm2':0.,'independentBookKgM2':0.,'independentBookJm2':0.,'noCloudLWParityWm2':0.,'sourceReplayMax':0.,'halfTdifferenceK':0.,'halfIceDifferenceKgM2':0.};
 mesh,z,dry,T,bank,support,ids=Q.inputs();T=T.copy();T[:,1]=210.;with_modern=np.load(P.parent/'Q-107/lower_pressure.npz')
 for case in results['cases']:
  path=P/case['archive']['name'];check(path.stat().st_size<800000 and hashlib.sha256(path.read_bytes()).hexdigest()==case['archive']['sha256'],'archive identity');j=case['id'];S=case['illuminanceS'];mu=case['mu'];alb=case['albedo'];
  with np.load(path) as f:
   for k in f.files:check(np.all(np.isfinite(f[k])),'finite '+k)
   q=f['q'];s=f['s'];q0=f['q0'];s0=f['s0'];I=q[:,5]-q[:,6]-q[:,7];tau=3*2.5*I/(4*917*4e-6);check(abs(tau.sum()-.15)<2e-6,'finite actual optically thin cloud');check(np.all(I>=0),'nonnegative opening cloud');check(np.max(abs(inventory(q,s,case['z'])[:2]-inventory(q0,s0,case['z'])[:2]))<1e-8,'same finite source, no new water')
   G=Q.col.geometry(q,Q.p);Temp=G['T'];Ts=Q.col.ground.surface_decode(s,Q.p,Q.CS,Q.CD)[0][0];clear=Q.moist_lw(float(Ts),Temp,q)
   for name,swon,lwon in [('clear',False,False),('sw_only',True,False),('lw_only',False,True),('both',True,True)]:
    pfx=name+'_';gt,ct,U,D=independently_LW(q,Temp,Ts,I,lwon);d=float(np.max(abs(gt-f[pfx+'lwgt'])/np.maximum(1,abs(gt))));errs['LWgasRelative']=max(errs['LWgasRelative'],d);check(d<1e-12,'independent actual gas opacity');d=float(np.max(abs(ct-f[pfx+'lwct'])));errs['LWcloudTau']=max(errs['LWcloudTau'],d);check(d<1e-12,'independent ice tau grouping');d=float(max(np.max(abs(U-f[pfx+'lwU'])),np.max(abs(D-f[pfx+'lwD']))));errs['LWinterfaceWm2']=max(errs['LWinterfaceWm2'],d);check(d<1e-10,'independent LW network');
    ground=float(np.sum(D[0]-U[0]));air=np.sum(U[:2]+D[1:]-U[1:]-D[:2],axis=1);olr=float(U[2].sum());check(max(abs(ground-f[pfx+'groundLW']),np.max(abs(air-f[pfx+'airLW'])),abs(olr-f[pfx+'OLR']))<1e-10,'LW layer heat and TOA');
    if not lwon:
     d=float(max(abs(ground-clear[0]),np.max(abs(air-clear[1])),abs(olr-clear[2])));errs['noCloudLWParityWm2']=max(errs['noCloudLWParityWm2'],d);check(d<1e-10,'actual clear Q101 parity')
    dir,sd,su,absorbed,effective=independently_SW(S,mu,alb,tau,swon);d=float(max(np.max(abs(dir-f[pfx+'swdirect'])),np.max(abs(sd-f[pfx+'swD'])),np.max(abs(su-f[pfx+'swU']))));errs['SWinterfaceWm2']=max(errs['SWinterfaceWm2'],d);check(d<1e-10,'independent SW radiosity');check(np.max(abs(absorbed-f[pfx+'cloudSW']))<1e-10,'independent cloud SW absorption');check(abs(.92*effective-f[pfx+'groundSW'])<1e-10,'Q101 background split')
    q1=f[pfx+'q'];s1=f[pfx+'s'];dd=inventory(q1,s1,case['z'])-inventory(q,s,case['z']);dd[2]-=30*(S-su[2]-olr);errs['independentBookKgM2']=max(errs['independentBookKgM2'],float(np.max(abs(dd[:2]))));errs['independentBookJm2']=max(errs['independentBookJm2'],float(abs(dd[2])));check(max(abs(dd[:2]))<1e-8 and abs(dd[2])<1e-3,'independent dry mass, water and TOA energy');check(np.max(abs(q1[:,0]-q[:,0]))<1e-12 and np.max(abs(q1[:,5]-q[:,5]))<1e-12 and s1[0,0]==s[0,0],'radiation does not transport/add water');
   # Replay actual crossed trajectory using original source. Endpoint 3600 Q101 parity checked by model for continued cells, source check here from archived q0 as well.
   low=case['source'].startswith('Q107');dt=137. if low else 300.
   if low:
    ii=int(np.where(with_modern['ids']==j)[0][0]);qs=with_modern['q0'][ii].copy();ss=with_modern['s0'][ii:ii+1].copy()
   else:qs,ss=Q.init(dry[j],T[j],bank[j],.5)
   check(np.array_equal(qs,q0) and np.array_equal(ss,s0),'actual parent archive/opening state');t=0.
   for rec in Q.q83.forcing(case['bracketStartSec'],dt):
    qs,ss,*_=Q.step(qs,ss,z[j],rec[0],Q.q83.sun(mesh,rec)[j],alb);t+=rec[0]
   check(np.array_equal(qs,f['left']) and np.array_equal(ss,f['lefts']),'actual full-step prefix')
   rec=m.forcing_at(t,case['fractionalStep']);qq,sss,*_=Q.step(qs,ss,z[j],rec[0],Q.q83.sun(mesh,rec)[j],alb);d=float(max(np.max(abs(qq-q)),np.max(abs(sss-s))));errs['sourceReplayMax']=max(errs['sourceReplayMax'],d);check(d<1e-8,'actual fractional prefix; no artificial cloud')
   # Confirm original eroding bracket contains optically thin point and terminal zero ice, not an interpolation of invented mass.
   rec=m.forcing_at(t,case['fullStepSec']);qq,sss,*_=Q.step(qs,ss,z[j],rec[0],Q.q83.sun(mesh,rec)[j],alb);check(np.array_equal(qq,f['right']) and np.array_equal(sss,f['rights']),'full crossing bracket');check(m.ice(qs)[1]>I[1]>m.ice(qq)[1]-1e-12,'actual phase crossing')
   h=f['half_q'];hh=Q.col.geometry(h,Q.p)['T'];b=case['controls']['both'];errs['halfTdifferenceK']=max(errs['halfTdifferenceK'],float(np.max(abs(hh-b['endT']))));errs['halfIceDifferenceKgM2']=max(errs['halfIceDifferenceKgM2'],float(np.max(abs(m.ice(h)-b['endIce']))));
 # All old thick positive cases must reject. No partial cap of mass.
 for row in results['rejectedArchives']:
  with np.load(P.parent/row['file']) as f:
   q=f[row['field']];I=np.maximum(0.,q[...,5]-q[...,6]-q[...,7]);tau=3*2.5*I.sum(1)/(4*917*4e-6);check(int((tau>.3).sum())==row['reject'] and row['reject']==row['positive'],'actual archived positive cloud exceeds thin cap')
 # Source extent checks and guards: low sun, thick ice and gas opacity table reject rather than cap/clamp.
 with np.load(P/'thick_day_257.npz') as f:
  q=f['q'].copy();s=f['s'].copy();tau=3*2.5*m.ice(q)/(4*917*4e-6);T=Q.col.geometry(q,Q.p)['T'];
  for fun in [lambda:m.sw(20.,.01,.23,tau,True),lambda:m.opacity(f['q0'],True),lambda:m.gas_tau(T,q*100),lambda:m.sw(1.,0.,.23,tau,True)]:
   try:fun()
   except ValueError:check(True,'fail closed')
   else:raise AssertionError('unsupported state accepted')
  # Heldout no-optics parity and 17-second actual heat from frozen qualifying state, angle and albedo unequal to main experiment.
  qq,ss,F,ar,res,led=m.heat(q,s,z[257],137.5,.51,.31,17.,sw_active=True,lw_active=True);dd=inventory(qq,ss,z[257])-inventory(q,s,z[257]);dd[2]-=17*(F['ASR']-F['OLR']);check(max(abs(dd[:2]))<1e-8 and abs(dd[2])<1e-3,'heldout actual phase+energy');heldout=dict(energyResidual=np.asarray(dd,float).tolist(),flux=m.jsonify(F),endIce=m.ice(qq).tolist())
 with_modern.close();out=dict(checks=N,errors=errs,heldout=heldout,sourceSha={q.name:hashlib.sha256(q.read_bytes()).hexdigest() for q in (P/'model.py',P/'results.json',Path(__file__))});(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('checks',N,errs,flush=True)
if __name__=='__main__':main()
