"""Independent actual terrain/moist Q66 flux, torque, phase and gauge audit."""
from pathlib import Path
import sys,importlib.util,hashlib,json
from dataclasses import replace
import numpy as np
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
f=D/'Q-66/sphere/core.py';sha=hashlib.sha256(f.read_bytes()).hexdigest();sp=load('q70_q66',f);ora=load('q70_q66oracle',D/'Q-49/phase-qa/oracle.py');th=ora.th
Q=json.loads((D/'Q-59/results.json').read_text());p=sp.Parameters(R=Q['dryR'],Tmin=155,Tmax=310)

def cols(q,m):
 a=np.asarray(q,LD);s=a[:,0];w=a[:,5];v=a[:,6];l=a[:,7];J=LD(m.radius)*np.sum(np.cross([0.,0.,1.],np.asarray(m.xyz,LD))*a[:,1:4],axis=1)+LD(p.rotation)*m.radius**2*(1-np.asarray(m.xyz[:,2],LD)**2)*s
 return np.column_stack((s,a[:,4],w,v,J,s-w,(w-v)-l,l))

def oracle_flux(q,z,m,p):
 # Independent reconstruction directly on sphere arcs, matching 4-Gauss advection;
 # pressure torque source separately integrates 16 nodes in arc length.
 s,u,T,P,w,v,d,i,C,R,l=sp.quantities(q,p,z);parts=np.column_stack((d,v,i,l));ratio=R/s;heatcap=C/s;H=(q[:,4]-p.g*z*s-.5*s*np.sum(u*u,axis=1))/s
 c=np.sqrt(1-m.xyz[:,2]**2);ee=np.cross([0.,0.,1.],m.xyz)/c[:,None];nn=np.cross(m.xyz,ee);U=np.sum(u*ee,axis=1)/c;V=np.sum(u*nn,axis=1);A=(.5*U*U+p.rotation*m.radius*U)/(ratio*T);h=np.maximum(z[m.l],z[m.r]);tau=np.cross(m.mid,m.normal);arc=m.length/(2*m.radius)
 def samples(n):
  x,w=leggauss(n);t=arc[:,None]*x;pos=np.cos(t)[:,:,None]*m.mid[:,None,:]+np.sin(t)[:,:,None]*tau[:,None,:];e=np.cross([0.,0.,1.],pos);cc=np.linalg.norm(e,axis=2);e/=cc[:,:,None];nor=np.cross(pos,e);en=np.sum(e*m.normal[:,None,:],axis=2);vn=np.sum(nor*m.normal[:,None,:],axis=2);dl=m.length[:,None]/2*w[None,:]
  def side(idx):
   flat=s[idx,None]*np.exp(A[idx,None]*(cc**2-c[idx,None]**2));ex=-p.g*(h-z[idx])[:,None]/(ratio[idx,None]*T[idx,None]);den=flat*np.exp(ex);ue=U[idx,None]*cc;un=V[idx,None];vel=ue*en+un*vn;P0=ratio[idx,None]*flat*T[idx,None];P1=P0*np.exp(ex);lam=abs(vel)+np.sqrt((1+ratio[idx,None]/heatcap[idx,None])*ratio[idx,None]*T[idx,None]);mass=den[:,:,None]*parts[idx,None,:]/s[idx,None,None];energy=den*(H[idx,None]+.5*(ue**2+un**2)+p.g*h[:,None]);J=den*m.radius*cc*(ue+p.rotation*m.radius*cc);return mass,energy,J,vel,lam,P1,P0*np.expm1(ex)
  return side(m.l),side(m.r),dl,m.radius*cc*en
 a,b,dl,K=samples(4);lam=np.maximum(a[4],b[4]);F=.5*(a[3]+lam);G=.5*(b[3]-lam);sp4=np.sum((F[:,:,None]*a[0]+G[:,:,None]*b[0])*dl[:,:,None],axis=1);FE=np.sum((F*a[1]+G*b[1]+.5*(a[5]*a[3]+b[5]*b[3]))*dl,axis=1);Jadv=np.sum((F*a[2]+G*b[2])*dl,axis=1)
 a,b,dl,K=samples(16);jl=np.sum(a[6]*K*dl,axis=1);jr=np.sum(b[6]*K*dl,axis=1);JF=Jadv+np.sum(.5*(a[5]+b[5])*K*dl,axis=1)
 F=np.column_stack((sp4.sum(axis=1),FE,sp4[:,1:].sum(axis=1),sp4[:,1],JF,sp4[:,0],sp4[:,2],sp4[:,3]));return F,jl,jr

def maxrel(a,b):return float(np.max(abs(a-b))/max(1,np.max(abs(a)),np.max(abs(b))))

def audit(q,z,m,p,sec,active=True):
 s=dict(stages=0,scatter=0.,face_flux_percol=[],torqueFace=0.,torqueTotal=0.,phaseT=0.,phaseMass=0.,phaseConserved=0.,zeroDonorOutgoing=0,areaEntropyMin=None,reportDiff=0.)
 AA=np.asarray(m.area,LD)
 def callback(**r):
  a,b=cols(r['old'],m),cols(r['raw'],m);F=np.asarray(r['flux'],LD);dt=LD(r['dt']);Y=np.zeros((m.n,8),LD);np.add.at(Y,m.l,-F);np.add.at(Y,m.r,F);Y*=dt/AA[:,None];Y[:,1]+=dt*np.asarray(r['heat'],LD);Y[:,4]+=dt*np.asarray(r['j_source'],LD);s['scatter']=max(s['scatter'],float(np.max(abs(b-a-Y)/np.maximum(1,np.maximum(abs(a),abs(b))))))
  Fo,jl,jr=oracle_flux(r['old'],z,m,p);err=[maxrel(F[:,i],Fo[:,i]) for i in range(8)];s['face_flux_percol']=np.maximum(s['face_flux_percol'],err).tolist() if s['face_flux_percol'] else err;s['torqueFace']=max(s['torqueFace'],maxrel(jl,r['j_face_left']),maxrel(jr,r['j_face_right']));s['torqueTotal']=max(s['torqueTotal'],float(abs(np.sum(jl-jr,dtype=LD)-np.sum(r['j_face_left']-r['j_face_right'],dtype=LD))/max(1,np.sum(abs(jl)+abs(jr),dtype=LD))))
  out=np.zeros((m.n,5),LD);ff=F[:,[0,5,3,6,7]];np.add.at(out,m.l,np.maximum(ff,0));np.add.at(out,m.r,np.maximum(-ff,0));stock=a[:,[0,5,3,6,7]];s['zeroDonorOutgoing']+=int(np.sum((stock==0)&(out>0)));s['phaseConserved']=max(s['phaseConserved'],float(np.max(abs(r['raw'][:,:6]-r['final'][:,:6]))))
  if active:
   qt=np.asarray(r['final'],LD).copy();qt[:,4]-=LD(p.g)*np.asarray(z,LD)*qt[:,0];T,V,I,L=ora.phase_from_q(qt,p);tt=sp.quantities(r['final'],p,z)[2];cc=cols(r['final'],m);s['phaseT']=max(s['phaseT'],float(np.max(abs(T-tt))));s['phaseMass']=max(s['phaseMass'],float(np.max(abs(np.column_stack((V,I,L))-cc[:,[3,6,7]])/np.maximum(1,qt[:,5,None]))))
  if r['entropy_gain'] is not None:
   def ent(q):
    q=np.asarray(q,LD);ss=q[:,0];w=q[:,5];v=q[:,6];d=ss-w;u=q[:,1:4]/ss[:,None];assert np.max(abs(w-v))<1e-10 and np.max(abs(q[:,7]))==0;H=q[:,4]-LD(p.g)*np.asarray(z,LD)*ss-.5*ss*np.sum(u*u,axis=1);TT=(H-LD(p.vapour_offset+p.href)*v)/(LD(p.cp)*d+LD(p.cpv)*v);return ora.area_entropy(TT,ss,w,v,np.zeros_like(v),np.zeros_like(v),p)
   ds=float(np.sum(AA*(ent(r['raw'])-ent(r['old'])))/np.sum(AA*a[:,0]));s['areaEntropyMin']=ds if s['areaEntropyMin'] is None else min(s['areaEntropyMin'],ds);s['reportDiff']=max(s['reportDiff'],abs(ds-r['entropy_gain']))
  s['stages']+=1
 out,info=sp.run(q,z,m,p,sec,active=active,audit_phase=active,on_flux=callback);return out,s,info

def main():
 m=sp.Mesh(2,Q['radiusM']);d=np.load(D/'Q-59/terrain-320.npz');assert np.array_equal(d['xyz'],m.xyz) and np.array_equal(d['meshArea'],m.area);dry=d['dryMassKgM2'][1];z=-Q['sourceGrid'][1]['Hm']*np.log(p.g*dry/Q['sourceGrid'][1]['referenceSeaLevelPa']);x,y,zz=m.xyz.T;rows=[]
 # Distinct actual MOLA mixed test with meridional velocity and exact-zero water patches.
 T=th.TM+4*y;w=np.where(x<-.4,0.,250+30*zz);s=dry+w;v=np.empty(m.n)
 for kind,idx in [('ice',T<=th.TM),('liquid',T>th.TM)]:v[idx]=th.sat_v(T[idx],s[idx],w[idx],p,kind)
 l=np.where(T>th.TM,w-v,0.);u=15*np.cross([0.,0.,1.],m.xyz)+4*(np.array([0.,0.,1.])-zz[:,None]*m.xyz);q=sp.state(s,T,w,v,l,m,p,z,u);out,qa,info=audit(q,z,m,p,600.);gauge=[]
 for dz,href in [(1e5,1e8),(-1e5,-1e8)]:
  pg=replace(p,href=href);a=q.copy();a[:,4]+=p.g*dz*a[:,0]+href*a[:,5];rr,ii=sp.run(a,z+dz,m,pg,600.);rr[:,4]-=p.g*dz*rr[:,0]+href*rr[:,5];gauge.append(dict(dz=dz,href=href,wind=float(np.max(np.linalg.norm(rr[:,1:4]/rr[:,0,None]-out[:,1:4]/out[:,0,None],axis=1))),water=float(np.max(abs(rr[:,5]-out[:,5]))),relative=maxrel(rr,out)))
 rows.append(dict(case='mixed-cross-triple-zero-water',qa=qa,ledger=info,gauge=gauge));print(rows[-1],flush=True)
 # Actual all-vapour terrain perturbed state, independently caloric-area entropy.
 T=Q['sourceGrid'][1]['TK'];fw=.001;Rmix=p.R*(1-fw)+p.Rv*fw;s=np.exp(-p.g*(z-z.min())/(Rmix*T))*(1+.012*y);s*=Q['finiteDryMassKg']/((1-fw)*(m.area@s));w=fw*s;q=sp.state(s,T,w,w,0,m,p,z);out,qa,info=audit(q,z,m,p,1200.);rows.append(dict(case='vapour-perturbation',qa=qa,ledger=info));print(rows[-1],flush=True)
 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
 (P/'q66-peer.json').write_text(json.dumps(dict(sourceSha=sha,records=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
