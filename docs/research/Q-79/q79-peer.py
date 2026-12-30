"""Independent Q79 local stencil/trace, shared finite donor, mixed gauge and low torque."""
from pathlib import Path
import sys,importlib.util,hashlib,json
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
f=D/'Q-79/sphere/core.py';sha=hashlib.sha256(f.read_bytes()).hexdigest();sp=load('q81_q79',f);peer=load('q81_q66_peer',D/'Q-66/q66-peer.py');ora=peer.ora;th=ora.th
Q=peer.Q;p=peer.p

def maxrel(a,b):return float(np.max(abs(a-b))/max(1,np.max(abs(a)),np.max(abs(b))))
def cols(q,m):return peer.cols(q,m)

def entropy(q,z,p):
 q=np.asarray(q,LD);ss=q[:,0];w=q[:,5];v=q[:,6];d=ss-w;u=q[:,1:4]/ss[:,None];assert np.max(abs(w-v))<1e-10 and np.max(abs(q[:,7]))==0;H=q[:,4]-LD(p.g)*np.asarray(z,LD)*ss-.5*ss*np.sum(u*u,axis=1);TT=(H-LD(p.vapour_offset+p.href)*v)/(LD(p.cp)*d+LD(p.cpv)*v);return ora.area_entropy(TT,ss,w,v,np.zeros_like(v),np.zeros_like(v),p)

def audit(q,z,m,p,sec,active=True,high=True):
 s=dict(stages=0,scatter=0.,lowScatter=0.,blend=0.,lowFluxPercol=[],torqueFace=0.,torqueTotal=0.,phaseT=0.,phaseMass=0.,phaseConserved=0.,zeroDonorOutgoing=0,areaEntropyMin=None,anchorEntropyMin=None,reportDiff=0.,localRepairs=0,allZeroAlpha=0,stencilError=0.,edgeWeightError=0.,traceWeightError=0.,zeroWeightFluxExact=True,grossMax=0.,grossViolation=0.,highEdges=0,blockedEdges=0,stageForbiddenAlpha=0)
 AA=np.asarray(m.area,LD);nb=[[] for _ in range(m.n)]
 for l,r in zip(m.l,m.r):nb[l].append(r);nb[r].append(l)
 nb=np.asarray(nb)
 def independent_weights(q,p,z):
  ss,u,T,P,w,v,d,i,C,R,l=sp.quantities(q,p,z);es=np.where(T<=th.TM,1.,1.)
  for kind,idx in [('ice',T<=th.TM),('liquid',T>th.TM)]:
   if np.any(idx):es[idx]=th.psat(T[idx],kind)
  ratio=p.g*ss*p.Rv*v/R/es;tt=np.maximum(0,np.minimum(1,(1-ratio-1e-6)/9e-6));return np.where((l==0)&(abs(w-v)<=16*np.finfo(float).eps*np.maximum(w,v)),tt**2*(3-2*tt),0.)
 def callback(**r):
  old=r['old'];a=cols(old,m);dt=LD(r['dt']);F=np.asarray(r['flux'],LD);L=np.asarray(r['low_flux'],LD);H=np.asarray(r['high_flux'],LD);alpha=np.asarray(r['alpha'],LD);assert np.all((alpha>=0)&(alpha<=1));check=L+alpha[:,None]*(H-L);cw=independent_weights(old,p,z);sw=np.minimum(cw,np.min(cw[nb],axis=1));expected=np.minimum(sw[m.l],sw[m.r]);ww=np.asarray(r['edge_weight']);twl=np.asarray(r['trace_weight_left']);twr=np.asarray(r['trace_weight_right']);s['stencilError']=max(s['stencilError'],float(np.max(abs(expected-r['stencil_weight']))));s['edgeWeightError']=max(s['edgeWeightError'],float(np.max(abs(ww-np.minimum(expected,np.minimum(twl,twr))))));s['zeroWeightFluxExact'] &= bool(np.array_equal(L[ww==0],H[ww==0]));s['highEdges']+=int((ww>0).sum());s['blockedEdges']+=int((ww==0).sum());s['stageForbiddenAlpha']+=int(np.sum((ww==0)&np.any(F!=L,axis=1)))
  # Independently inspect actual first-step reconstructed frozen traces via
  # read-only capture of the actual decoder input/output, no RHS mutation.
  if s['stages']==0:
   z0=float(z.min());zc=z-z0;qc=old.copy();qc[:,4]-=p.g*z0*qc[:,0]+p.href*qc[:,5];pp=replace(p,href=0.);rr=sp.Reconstruction(m);original=sp.q60.project_rows;captures=[]
   def hook(q0,pa,active):
    q1,ok=original(q0,pa,active);captures.append((q1.copy(),ok.copy()));return q1,ok
   sp.q60.project_rows=hook
   try:dd,K,co=rr.correction(qc,pp,zc,True)
   finally:sp.q60.project_rows=original
   eligible=np.flatnonzero(co['stencil_weight']>0)
   if len(eligible):
    assert len(captures)==2
    for (qf,ok),key in zip(captures,['trace_weight_left','trace_weight_right']):
     ids=np.flatnonzero(ok);expectedTrace=np.zeros(len(m.l));expectedTrace[eligible[ids]]=independent_weights(qf[ids],pp,np.zeros(len(ids)));s['traceWeightError']=max(s['traceWeightError'],float(np.max(abs(expectedTrace-co[key]))))
  s['blend']=max(s['blend'],float(np.max(abs(F-check)/np.maximum(1,np.maximum(abs(F),abs(check))))))
  for key,flux,st in [('raw',F,'scatter'),('low_raw',L,'lowScatter')]:
   b=cols(r[key],m);Y=np.zeros((m.n,8),LD);np.add.at(Y,m.l,-flux);np.add.at(Y,m.r,flux);Y*=dt/AA[:,None];Y[:,1]+=dt*np.asarray(r['heat'],LD);Y[:,4]+=dt*np.asarray(r['j_source'],LD);s[st]=max(s[st],float(np.max(abs(b-a-Y)/np.maximum(1,np.maximum(abs(a),abs(b))))))
  Fo,jl,jr=peer.oracle_flux(old,z,m,p);err=[maxrel(L[:,i],Fo[:,i]) for i in range(8)];s['lowFluxPercol']=np.maximum(s['lowFluxPercol'],err).tolist() if s['lowFluxPercol'] else err;s['torqueFace']=max(s['torqueFace'],maxrel(jl,r['j_face_left']),maxrel(jr,r['j_face_right']));s['torqueTotal']=max(s['torqueTotal'],float(abs(np.sum(jl-jr,dtype=LD)-np.sum(r['j_face_left']-r['j_face_right'],dtype=LD))/max(1,np.sum(abs(jl)+abs(jr),dtype=LD))))
  out=np.zeros((m.n,5),LD);ff=F[:,[0,5,3,6,7]];np.add.at(out,m.l,np.maximum(ff,0));np.add.at(out,m.r,np.maximum(-ff,0));stock=a[:,[0,5,3,6,7]];gross=dt*out/AA[:,None];frac=np.divide(gross,stock,out=np.zeros_like(gross),where=stock>0);s['grossMax']=max(s['grossMax'],float(frac.max()));s['grossViolation']=max(s['grossViolation'],float(np.max(np.maximum(0,gross-stock))));s['zeroDonorOutgoing']+=int(np.sum((stock==0)&(out>0)));s['phaseConserved']=max(s['phaseConserved'],float(np.max(abs(r['raw'][:,:6]-r['final'][:,:6]))),float(np.max(abs(r['low_raw'][:,:6]-r['low_final'][:,:6]))))
  if active:
   for vv in (r['final'],r['low_final']):
    qt=np.asarray(vv,LD).copy();qt[:,4]-=LD(p.g)*np.asarray(z,LD)*qt[:,0];T,V,I,LL=ora.phase_from_q(qt,p);tt=sp.quantities(vv,p,z)[2];cc=cols(vv,m);s['phaseT']=max(s['phaseT'],float(np.max(abs(T-tt))));s['phaseMass']=max(s['phaseMass'],float(np.max(abs(np.column_stack((V,I,LL))-cc[:,[3,6,7]])/np.maximum(1,qt[:,5,None]))))
  if r['entropy_gain'] is not None:
   den=np.sum(AA*a[:,0]);ds=float(np.sum(AA*(entropy(r['raw'],z,p)-entropy(old,z,p)))/den);lo=float(np.sum(AA*(entropy(r['low_raw'],z,p)-entropy(old,z,p)))/den);s['areaEntropyMin']=ds if s['areaEntropyMin'] is None else min(s['areaEntropyMin'],ds);s['anchorEntropyMin']=lo if s['anchorEntropyMin'] is None else min(s['anchorEntropyMin'],lo);s['reportDiff']=max(s['reportDiff'],abs(ds-r['entropy_gain']),abs(lo-r['entropy_anchor_gain']))
  s['localRepairs']+=int(r['correction_stats']['entropy_shrink_rounds']>0 and np.any(alpha==1) and np.any(alpha<1));s['allZeroAlpha']+=int(np.all(alpha==0));s['stages']+=1
 out,info=sp.run(q,z,m,p,sec,active=active,high=high,audit_phase=active,on_flux=callback);return out,s,info

def directional(q,z,m,p):
 # Actual canonical terrain state; compare per-face derivative with an independent
 # finite difference in extensive gas species, absolute J, north momentum, total E.
 z0=z.min();zc=z-z0;q=np.asarray(q,float).copy();q[:,4]-=p.g*z0*q[:,0];rec=sp.Reconstruction(m);delta,K,_=rec.correction(q,p,zc,False);dt=30.;a=np.ones(len(m.l));score=sp.entropy_edge_score(q,m,p,zc,rec,delta,K,a,dt)
 c=np.sqrt(1-np.asarray(m.xyz[:,2],LD)**2);e=np.asarray(np.cross([0.,0.,1.],m.xyz),LD)/c[:,None];n=np.cross(np.asarray(m.xyz,LD),e);Cc=cols(q,m);q=np.asarray(q,LD);kk=np.sum(q[:,1:4]*n,axis=1);zz=np.column_stack((Cc[:,0],Cc[:,1],Cc[:,2],Cc[:,3],Cc[:,4],kk));df=np.column_stack((delta[:,:5],K)).astype(LD);AA=np.asarray(m.area,LD)
 def reconstruct(zz,ids):
  s,E,w,v,J,k=zz.T;me=J/(LD(m.radius)*c[ids])-LD(p.rotation)*m.radius*c[ids]*s;mom=me[:,None]*e[ids]+k[:,None]*n[ids];return np.column_stack((s,mom,E,w,v,np.zeros_like(w)))
 ids=np.argsort(abs(score))[-64:];errs=[];signs=[]
 for edge in ids:
  cells=np.array([m.l[edge],m.r[edge]]);b=zz[cells];d=np.array([-1.,1.],LD)[:,None]*LD(dt)*df[edge]/AA[cells,None];tau=LD(.001)
  exact=np.sum(AA[cells]*(entropy(reconstruct(b+tau*d,cells),zc[cells],p)-entropy(reconstruct(b-tau*d,cells),zc[cells],p)))/(2*tau)
  errs.append(float(abs(exact-LD(score[edge]))/max(1.,abs(exact))));signs.append(bool(exact*score[edge]>0))
 return dict(edges=len(ids),max_relative=max(errs),sign_matches=sum(signs))

def donor_test(m,z,dry):
 rng=np.random.default_rng(7954);x,y,zz=m.xyz.T;T=Q['sourceGrid'][1]['TK'];w=dry*np.where(x<0,0.,.0004);q=sp.state(dry,T,w,w,0,m,p,z);z0=z.min();zc=z-z0;qc=q.copy();qc[:,4]-=p.g*z0*qc[:,0];rec=sp.Reconstruction(m);rhs,F,meta=rec.calc(qc,p,zc);st=dict(cases=0,maxAlphaError=0.,maxGross=0.,exactZeroOutgoing=0,limitedNonzero=0,zeroAlpha=0)
 old=cols(qc,m)[:,[0,5,3,6,7]];dt=30.;l,r=m.l,m.r;stock=old*m.area[:,None]/dt
 for k in range(24):
  F0=F[:,[0,5,3,6,7]];D=rng.normal(size=(len(l),4))*np.array([1e13,1e10,0.,0.])[None,:]
  if k%4==0:D[rng.choice(len(l),len(l)//20,replace=False),2]=1e8
  H=F.copy();H[:,[5,3,6,7]]=F[:,[5,3,6,7]]+D;H[:,0]=H[:,[5,3,6,7]].sum(axis=1);H[:,2]=H[:,[3,6,7]].sum(axis=1);FH=H[:,[0,5,3,6,7]];out0=np.zeros_like(stock);np.add.at(out0,l,np.maximum(F0,0));np.add.at(out0,r,np.maximum(-F0,0));el=np.maximum(0,np.maximum(FH,0)-np.maximum(F0,0));er=np.maximum(0,np.maximum(-FH,0)-np.maximum(-F0,0));B=np.maximum(0,(1-64*np.finfo(float).eps)*stock-out0);dem=np.zeros((m.n,3,5));cnt=np.zeros(m.n,int)
  for edge,(ii,jj) in enumerate(zip(l,r)):dem[ii,cnt[ii]]=el[edge];cnt[ii]+=1;dem[jj,cnt[jj]]=er[edge];cnt[jj]+=1
  # Independently invert sum min(demand,tau) by monotone bisection, not sorted formula.
  lo=np.zeros_like(B);hi=dem.max(axis=1)
  for _ in range(100):
   mid=(lo+hi)/2;en=np.sum(np.minimum(dem,mid[:,None,:]),axis=1)>B;hi=np.where(en,mid,hi);lo=np.where(en,lo,mid)
  tau=lo;ratl=np.divide(tau[l],el,out=np.ones_like(el),where=el>0);ratr=np.divide(tau[r],er,out=np.ones_like(er),where=er>0);expect=np.minimum(1,np.minimum(ratl.min(axis=1),ratr.min(axis=1)));a=sp.donor_limiter(qc,F,H,dt,m,rec);st['maxAlphaError']=max(st['maxAlphaError'],float(np.max(abs(a-expect))));fin=F0+a[:,None]*(FH-F0);out=np.zeros_like(stock);np.add.at(out,l,np.maximum(fin,0));np.add.at(out,r,np.maximum(-fin,0));st['exactZeroOutgoing']+=int(np.sum((stock==0)&(out>0)));st['maxGross']=max(st['maxGross'],float(np.max(np.divide(out,stock,out=np.zeros_like(out),where=stock>0))));st['limitedNonzero']+=int(np.sum((a>0)&(a<1)));st['zeroAlpha']+=int(np.sum(a==0));st['cases']+=1
 return st

def main():
 m=sp.Mesh(2,Q['radiusM']);d=np.load(D/'Q-59/terrain-320.npz');assert np.array_equal(d['xyz'],m.xyz) and np.array_equal(d['meshArea'],m.area);dry=d['dryMassKgM2'][1];z=-Q['sourceGrid'][1]['Hm']*np.log(p.g*dry/Q['sourceGrid'][1]['referenceSeaLevelPa']);x,y,zz=m.xyz.T;rows=[]
 # Held-out mixed exact-zero and meridional flow from prior independent Q66 case.
 T=th.TM+4*y;w=np.where(x<-.4,0.,250+30*zz);ss=dry+w;v=np.empty(m.n)
 for kind,idx in [('ice',T<=th.TM),('liquid',T>th.TM)]:v[idx]=th.sat_v(T[idx],ss[idx],w[idx],p,kind)
 l=np.where(T>th.TM,w-v,0.);u=15*np.cross([0.,0.,1.],m.xyz)+4*(np.array([0.,0.,1.])-zz[:,None]*m.xyz);q=sp.state(ss,T,w,v,l,m,p,z,u);out,qa,info=audit(q,z,m,p,600.);gauge=[]
 for dz,href in [(1e5,1e8),(-1e5,-1e8),(1e5,7e6),(-1e5,-7e6)]:
  pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,ii=sp.run(a,z+dz,m,pg,600.);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5];gauge.append(dict(dz=dz,href=href,wind=float(np.max(np.linalg.norm(rr[:,1:4]/rr[:,0,None]-out[:,1:4]/out[:,0,None],axis=1))),water=float(np.max(abs(rr[:,5]-out[:,5]))),relative=maxrel(rr,out),alpha=[info['mean_alpha'],ii['mean_alpha']],invalidFaces=[info['invalid_high_faces'],ii['invalid_high_faces']]))
 rows.append(dict(case='mixed-cross-triple-zero-water',qa=qa,ledger=info,gauge=gauge));print(rows[-1],flush=True)
 # Actual all-vapour terrain perturbed state, independently caloric-area entropy.
 T=Q['sourceGrid'][1]['TK'];fw=.001;Rmix=p.R*(1-fw)+p.Rv*fw;ss=np.exp(-p.g*(z-z.min())/(Rmix*T))*(1+.012*y);ss*=Q['finiteDryMassKg']/((1-fw)*(m.area@ss));w=fw*ss;q=sp.state(ss,T,w,w,0,m,p,z);direction=directional(q,z,m,p);out,qa,info=audit(q,z,m,p,3600.);rows.append(dict(case='vapour-perturbation',qa=qa,ledger=info,directional=direction));print(rows[-1],flush=True)
 # Sharp exact-zero gas front on actual MOLA; no active condensation.
 ss=dry*(1+.01*y);w=ss*np.where(x<0,0.,.0004);q=sp.state(ss,T,w,w,0,m,p,z,u);out,qa,info=audit(q,z,m,p,600.,active=False);gauge=[]
 for dz,href in [(1e5,1e8),(-1e5,-1e8)]:
  pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,ii=sp.run(a,z+dz,m,pg,600.,active=False);rr[:,4]-=pg.href*rr[:,5]+p.g*dz*rr[:,0];gauge.append(dict(dz=dz,href=href,wind=float(np.max(np.linalg.norm(rr[:,1:4]/rr[:,0,None]-out[:,1:4]/out[:,0,None],axis=1))),water=float(np.max(abs(rr[:,5]-out[:,5]))),relative=maxrel(rr,out)))
 rows.append(dict(case='sharp-gas-zero-front',qa=qa,ledger=info,gauge=gauge));print(rows[-1],flush=True)

 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
 (P/'q79-peer.json').write_text(json.dumps(dict(sourceSha=sha,records=rows,donorLimiter=donor_test(m,z,dry)),indent=2,allow_nan=False))
if __name__=='__main__':main()
