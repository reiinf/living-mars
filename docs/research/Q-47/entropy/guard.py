"""Finite temporal guard, not an unconditional entropy-stable time integrator.
Runs actual frozen transport SSPRK2, then local nonlinear phase projection.
Only closed flat/spherical cases: no external heat, drag, mass or moisture.
No global rescaling, no species flooring, no state correction.
"""
import numpy as np
from pathlib import Path
import importlib.util,sys
ROOT=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj
thermo=module('q47_guard_q45_thermo',ROOT/'Q-45'/'thermo'/'thermo.py')
LD=np.longdouble
class RejectStep(ValueError): pass
class UnsupportedDomain(RuntimeError): pass
class GuardExhausted(RuntimeError): pass

def components(q):
    """Exact arithmetic convention of q7/q8; never floor or remove species."""
    q=np.asarray(q)
    if q.ndim!=2 or q.shape[1] not in (7,8) or not np.all(np.isfinite(q)):
        raise UnsupportedDomain('nonfinite/invalid q7 or q8')
    s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7] if q.shape[1]==8 else np.zeros_like(s);i=(w-v)-l;d=s-w
    m=np.column_stack((d,v,i,l))
    if np.any(d<=0) or np.any(m[:,1:]<0):
        raise RejectStep('nonpositive dry or negative water constituent')
    return m

def domain(q):
    m=components(q)
    return dict(dry_positive=True,vapour='absent' if np.all(m[:,1]==0) else ('interior' if np.all(m[:,1]>0) else 'mixed_zero'),
                ice='absent' if np.all(m[:,2]==0) else ('interior' if np.all(m[:,2]>0) else 'mixed_zero'),
                liquid='absent' if np.all(m[:,3]==0) else ('interior' if np.all(m[:,3]>0) else 'mixed_zero'))

def global_bilinear(a,x):
    return np.sum(np.asarray(a,LD)*np.asarray(x,LD),dtype=LD)

def delta(old,new,a,mass,entropy,p):
    return float(global_bilinear(a,np.asarray(entropy(new,p),LD)-np.asarray(entropy(old,p),LD))/LD(mass))

def _entropy_finite(q,entropy,p):
    v=np.asarray(entropy(q,p),LD)
    if v.shape!=(len(q),) or not np.all(np.isfinite(v)):raise UnsupportedDomain('entropy undefined at represented state')
    return v

def phase_project(q,mod,p,*,tol):
    """Phase has no external transport. Check each local S_p, not only sum.
    Use an entropy tolerance in J/(kg K), local mass actual sigma.
    """
    q=np.asarray(q,float);components(q);mod.quantities(q,p)
    r=np.asarray(mod.phase(q,p),float)
    components(r);mod.quantities(r,p)
    if not np.array_equal(q[:,:6],r[:,:6]):
        raise UnsupportedDomain('phase projection modified conserved state')
    s0=_entropy_finite(q,mod.entropy_pressure,p);s1=_entropy_finite(r,mod.entropy_pressure,p)
    gain=(s1-s0)/np.asarray(q[:,0],LD)
    if np.min(gain)<-tol:raise RejectStep('local phase pressure entropy decreased')
    return r,np.asarray(gain,LD)

def donor(q,F,m,dt):
    """Actual integrated flux, columns [F,E,W,V,J,D,I,(L)], using represented
    dry/vapour/ice/liquid. Gross outgoing budget independent of signed net.
    """
    if F.ndim!=2 or F.shape[0]!=len(m.l) or F.shape[1] not in (7,8) or not np.all(np.isfinite(F)):
        raise UnsupportedDomain('invalid integrated face flux')
    s=q[:,0];a=np.asarray(m.area,dtype=float)
    sp=components(q)
    fl=np.column_stack((F[:,0],F[:,5],F[:,3],F[:,6],F[:,7] if F.shape[1]==8 else np.zeros(len(F))))
    mass=np.column_stack((s,sp));out=np.zeros_like(mass)
    np.add.at(out,m.l,np.maximum(fl,0));np.add.at(out,m.r,np.maximum(-fl,0));out*=dt/a[:,None]
    if np.any((mass==0)&(out>0)):raise UnsupportedDomain('zero species has positive gross outgoing integrated face flux')
    frac=np.divide(out,mass,out=np.zeros_like(out),where=mass>0)
    if np.any(frac>1.-32*np.finfo(float).eps):raise RejectStep('gross donor positivity bound')
    return float(np.max(frac))

def run(q,m,p,mod,seconds,*,high=True,kind='auto',active=True,dtmax=np.inf,
        tolerance=2e-11,negative_budget=2e-9,dtmin=1e-4,max_retries=24,
        on_step=None,rec=None,liquid_reduced=False):
    """Actual operator wrapper, not mod.run. Frozen-phase SSPRK2 plus phase
    splitting. Explicit numerical acceptance criteria and total loss budget.
    Runtime/zero topology errors fail closed and do NOT endlessly shrink dt.
    """
    if not (np.isfinite(seconds) and seconds>=0 and dtmax>0 and tolerance>=0 and negative_budget>=0 and dtmin>0 and 0<=max_retries<=100):
        raise ValueError('bad time/guard parameters')
    if getattr(p,'drag',0)!=0:raise ValueError('closed guard excludes drag and heat')
    q=np.asarray(q,dtype=float).copy()
    if q.shape[0]!=m.n:raise ValueError('state size mismatch')
    components(q);mod.quantities(q,p)
    if liquid_reduced and (q.shape[1]!=8 or kind!='liquid' or not np.array_equal(q[:,7],q[:,5]-q[:,6])):
        raise UnsupportedDomain('reduced liquid mode requires exact initial L=W−V in declared liquid branch')
    def euler(a,dt,r):
        b=a+dt*r
        if liquid_reduced:
            # L is not evolved independently: one-family liquid conserved
            # flux is the residual F_W−F_V. Check derivative identity;
            # dependent coordinate obtained from two actual conserved updates.
            defect=np.max(abs(r[:,7]-(r[:,5]-r[:,6]))/np.maximum(1.e-20,np.maximum(abs(r[:,7]),abs(r[:,5])+abs(r[:,6]))))
            if defect>1.e-8:raise UnsupportedDomain('liquid RHS not compatible with reduced coordinate constraint')
            b[:,7]=b[:,5]-b[:,6]
        return b
    if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1.,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
    a=np.asarray(m.area,dtype=LD);mass=global_bilinear(a,q[:,0]);orig=q.copy()
    initial_phase=np.zeros(len(q),dtype=LD)
    if active:q,initial_phase=phase_project(q,mod,p,tol=tolerance)
    initial_gain=global_bilinear(a,np.asarray(q[:,0],LD)*initial_phase)/mass
    if rec is None:rec=mod.Reconstruction(m,high=high,kind=kind)
    stats=dict(steps=0,retries=0,reject_entropy=0,reject_positivity=0,temporal_guard_min_delta=float('inf'),
        phase_guard_min_delta=float(np.min(initial_phase)),initial_phase_delta=float(initial_gain),transport_negative_loss=0.,phase_negative_loss=float(global_bilinear(a,np.asarray(q[:,0],LD)*np.maximum(-initial_phase,0))/mass),
        cumulative_transport_delta=0.,sum_phase_delta=float(initial_gain),max_gross_donor=0.,min_dt=float('inf'))
    if stats['phase_negative_loss']>negative_budget:raise GuardExhausted('initial phase entropy loss budget')
    t=0.;last_dt=min(dtmax,float(mod.bound(q,m,p))*.8)
    while t<seconds:
        s0=_entropy_finite(q,mod.entropy_area,p)
        dt=min(seconds-t,float(mod.bound(q,m,p))*.8,dtmax,last_dt*1.25)
        retries=0
        while True:
            try:
                # A mixed exact-zero gas state is unsupported by actual
                # entropy-variable high-order operator; failure is immediate.
                # A separate LLF fallback may be passed explicitly as rec.
                r1,F1,_=rec.calc(q,p,limited=True,work=True)
                d1=donor(q,F1,m,dt);y=euler(q,dt,r1);components(y);mod.quantities(y,p)
                r2,F2,_=rec.calc(y,p,limited=True,work=True)
                d2=donor(y,F2,m,dt);ye=euler(y,dt,r2);components(ye);mod.quantities(ye,p)
                z=.5*(q+ye)
                if liquid_reduced:z[:,7]=z[:,5]-z[:,6]
                components(z);mod.quantities(z,p)
                SA1=_entropy_finite(z,mod.entropy_area,p)
                dS=float(global_bilinear(a,SA1-s0)/mass)
                if dS < -tolerance:raise RejectStep('transport entropy decreased')
                # A local pressure-entropy check follows the whole frozen step.
                if active:r,pg=phase_project(z,mod,p,tol=tolerance)
                else:r=z;pg=np.zeros(len(q),dtype=LD)
                phase_loss=float(global_bilinear(a,np.asarray(r[:,0],LD)*np.maximum(-pg,0))/mass)
                phase_delta=float(global_bilinear(a,np.asarray(r[:,0],LD)*pg)/mass)
                if stats['transport_negative_loss']+max(-dS,0)>negative_budget or stats['phase_negative_loss']+phase_loss>negative_budget:
                    # Decrease dt while possible; no sneaking through per-step tolerance.
                    raise RejectStep('cumulative entropy loss budget')
                break
            except (RejectStep,ValueError,FloatingPointError) as e:
                if 'entropy' in str(e):stats['reject_entropy']+=1
                else:stats['reject_positivity']+=1
                stats['retries']+=1;retries+=1;dt*=.5
                if dt<dtmin or retries>max_retries:raise GuardExhausted(f'bounded temporal guard at t={t:.9g}s, dt={dt:.9g}s: {e}') from e
        stats['steps']+=1;stats['temporal_guard_min_delta']=min(stats['temporal_guard_min_delta'],dS)
        stats['phase_guard_min_delta']=min(stats['phase_guard_min_delta'],float(np.min(pg)))
        stats['transport_negative_loss']+=max(-dS,0);stats['phase_negative_loss']+=phase_loss
        stats['cumulative_transport_delta']+=dS;stats['sum_phase_delta']+=phase_delta
        stats['max_gross_donor']=max(stats['max_gross_donor'],d1,d2);stats['min_dt']=min(stats['min_dt'],dt)
        if on_step is not None:on_step(old=q,stage1=y,stage2=ye,transported=z,final=r,flux1=F1,flux2=F2,dt=dt,transport_delta=dS,phase_gain=pg)
        q=r;t+=dt;last_dt=dt
        if stats['steps']>1_000_000:raise GuardExhausted('runtime steps limit')
    now=lambda x,k:global_bilinear(a,x[:,k])
    stats.update(total_relative=float((now(q,0)-now(orig,0))/max(LD(1),abs(now(orig,0)))),
                 water_relative=float((now(q,5)-now(orig,5))/max(LD(1),abs(now(orig,5)))),
                 energy_relative=float((now(q,4)-now(orig,4))/max(LD(1),abs(now(orig,4)))),
                 axial_relative=float(global_bilinear(a,mod.j_density(q,m,p)-mod.j_density(orig,m,p))/max(LD(1),global_bilinear(a,abs(mod.j_density(orig,m,p))))),
                 seconds=t,domain=domain(q),liquid_reduced=liquid_reduced)
    for k in ('temporal_guard_min_delta','min_dt'):
        if not np.isfinite(stats[k]):stats[k]=None
    return q,stats
