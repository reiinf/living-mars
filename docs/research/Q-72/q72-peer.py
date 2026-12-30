"""Independent Q72 accepted high/low common flux, terrain torque, phase, gauge, entropy derivative."""
from pathlib import Path
import sys,importlib.util,hashlib,json
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
f=D/'Q-72/sphere'/('core-pre-domain.py' if '--pre-domain' in sys.argv else 'core-hard-cutoff.py' if '--hard-cutoff' in sys.argv else 'core.py');sha=hashlib.sha256(f.read_bytes()).hexdigest();sp=load('q75_q72',f);peer=load('q75_q66_peer',D/'Q-66/q66-peer.py');ora=peer.ora;th=ora.th
Q=peer.Q;p=peer.p

def maxrel(a,b):return float(np.max(abs(a-b))/max(1,np.max(abs(a)),np.max(abs(b))))
def cols(q,m):return peer.cols(q,m)

def entropy(q,z,p):
 q=np.asarray(q,LD);ss=q[:,0];w=q[:,5];v=q[:,6];d=ss-w;u=q[:,1:4]/ss[:,None];assert np.max(abs(w-v))<1e-10 and np.max(abs(q[:,7]))==0;H=q[:,4]-LD(p.g)*np.asarray(z,LD)*ss-.5*ss*np.sum(u*u,axis=1);TT=(H-LD(p.vapour_offset+p.href)*v)/(LD(p.cp)*d+LD(p.cpv)*v);return ora.area_entropy(TT,ss,w,v,np.zeros_like(v),np.zeros_like(v),p)

def audit(q,z,m,p,sec,active=True,high=True):
 s=dict(stages=0,scatter=0.,lowScatter=0.,blend=0.,lowFluxPercol=[],torqueFace=0.,torqueTotal=0.,phaseT=0.,phaseMass=0.,phaseConserved=0.,zeroDonorOutgoing=0,areaEntropyMin=None,anchorEntropyMin=None,reportDiff=0.,localRepairs=0,allZeroAlpha=0)
 AA=np.asarray(m.area,LD)
 def callback(**r):
  old=r['old'];a=cols(old,m);dt=LD(r['dt']);F=np.asarray(r['flux'],LD);L=np.asarray(r['low_flux'],LD);H=np.asarray(r['high_flux'],LD);alpha=np.asarray(r['alpha'],LD);assert np.all((alpha>=0)&(alpha<=1));check=L+alpha[:,None]*(H-L);s['blend']=max(s['blend'],float(np.max(abs(F-check)/np.maximum(1,np.maximum(abs(F),abs(check))))))
  for key,flux,st in [('raw',F,'scatter'),('low_raw',L,'lowScatter')]:
   b=cols(r[key],m);Y=np.zeros((m.n,8),LD);np.add.at(Y,m.l,-flux);np.add.at(Y,m.r,flux);Y*=dt/AA[:,None];Y[:,1]+=dt*np.asarray(r['heat'],LD);Y[:,4]+=dt*np.asarray(r['j_source'],LD);s[st]=max(s[st],float(np.max(abs(b-a-Y)/np.maximum(1,np.maximum(abs(a),abs(b))))))
  Fo,jl,jr=peer.oracle_flux(old,z,m,p);err=[maxrel(L[:,i],Fo[:,i]) for i in range(8)];s['lowFluxPercol']=np.maximum(s['lowFluxPercol'],err).tolist() if s['lowFluxPercol'] else err;s['torqueFace']=max(s['torqueFace'],maxrel(jl,r['j_face_left']),maxrel(jr,r['j_face_right']));s['torqueTotal']=max(s['torqueTotal'],float(abs(np.sum(jl-jr,dtype=LD)-np.sum(r['j_face_left']-r['j_face_right'],dtype=LD))/max(1,np.sum(abs(jl)+abs(jr),dtype=LD))))
  out=np.zeros((m.n,5),LD);ff=F[:,[0,5,3,6,7]];np.add.at(out,m.l,np.maximum(ff,0));np.add.at(out,m.r,np.maximum(-ff,0));stock=a[:,[0,5,3,6,7]];s['zeroDonorOutgoing']+=int(np.sum((stock==0)&(out>0)));s['phaseConserved']=max(s['phaseConserved'],float(np.max(abs(r['raw'][:,:6]-r['final'][:,:6]))),float(np.max(abs(r['low_raw'][:,:6]-r['low_final'][:,:6]))))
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

def boundary():
 # Exact cutoff is intentionally a negative control for universal gauge.
 if not hasattr(sp,'high_domain'):return None
 m=sp.Mesh(2,Q['radiusM']);d=np.load(D/'Q-59/terrain-320.npz');dry=d['dryMassKgM2'][1];z=-Q['sourceGrid'][1]['Hm']*np.log(p.g*dry/Q['sourceGrid'][1]['referenceSeaLevelPa']);T=Q['sourceGrid'][1]['TK'];idx=13;s=dry.copy();w=s*.001;gauges=[(1e5,1e8),(-1e5,-1e8),(1e5,-1e8),(-1e5,1e8)];rows=[]
 for r in ([1-1e-5,1-5e-6,1-2e-6,1-1e-6,1-.5e-6] if hasattr(sp,'high_weight') else [1-2e-6,1-1e-6,1-.5e-6]):
  pv=sp.thermo.psat(np.asarray(T),'ice')*r;w1=w.copy();w1[idx]=pv*p.R*s[idx]/(p.Rv*p.g*s[idx]-pv*(p.Rv-p.R));q=sp.state(s,T,w1,w1,0,m,p,z);control=dict(ratio=r,domain=sp.high_domain(q,p,z),gauges=[]);actual=(r==1-1e-6 or (hasattr(sp,'high_weight') and r in (1-5e-6,1-1e-5)))
  if hasattr(sp,'high_weight'):control['weight']=sp.high_weight(q,p,z)
  if actual:
   ref,lo=sp.run(q,z,m,p,300.,active=False);control['actualBase']=[lo['high_eligible_steps'],lo['high_skipped_saturation_steps'],lo['steps']]
  for dz,href in gauges:
   pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];g=dict(dz=dz,href=href,domain=sp.high_domain(a,pg,z+dz))
   if hasattr(sp,'high_weight'):g['weight']=sp.high_weight(a,pg,z+dz)
   if actual:
    rr,hi=sp.run(a,z+dz,m,pg,300.,active=False);rr[:,4]-=href*rr[:,5]+p.g*dz*rr[:,0];g.update(steps=[hi['high_eligible_steps'],hi['high_skipped_saturation_steps'],hi['steps']],wind=float(np.max(np.linalg.norm(rr[:,1:4]/rr[:,0,None]-ref[:,1:4]/ref[:,0,None],axis=1))),water=float(np.max(abs(rr[:,5]-ref[:,5]))))
   control['gauges'].append(g)
  rows.append(control)
 return dict(scope='constructed saturation decision boundary, including smooth transition when supported; not universal invariance',cases=rows)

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
 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
 (P/('q72-peer-pre-gauge.json' if '--pre-domain' in sys.argv else 'q72-peer-hard-cutoff.json' if '--hard-cutoff' in sys.argv else 'q72-peer.json')).write_text(json.dumps(dict(sourceSha=sha,records=rows,boundary=boundary()),indent=2,allow_nan=False))
if __name__=='__main__':main()
