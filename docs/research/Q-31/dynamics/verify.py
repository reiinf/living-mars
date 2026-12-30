import json
import numpy as np
from model import *
def case(n):
    x=np.arange(n)*1e6/n
    X,Y=np.meshgrid(x,x)
    z=1800*np.sin(2*np.pi*X/1e6)*np.cos(2*np.pi*Y/1e6)
    return X,Y,z
def main():
    report={}
    X,Y,z=case(40); p=Parameters(25000,25000,f=9e-5,drag=1e-5)
    for topo in (z,np.zeros_like(z)):
        q=state(equilibrium(topo,p,636/p.g)); out,log=run(q,topo,p,88775)
        err=float(np.max(np.abs(out-q)))
        assert err<1e-10
        report['topography' if np.max(topo)>0 else 'flat']={'max_state_difference':err,**log}
    # Independent linear acoustic exact solution on flat ring from small density cosine, zero velocity.
    rows=[]
    for n in (24,48,96,192):
        p=Parameters(1e6/n,1e6/4)
        x=(np.arange(n)+.5)*p.dx; X=np.tile(x,(4,1)); z=np.zeros_like(X)
        k=2*np.pi/1e6; eps=1e-5; t=1000; c=np.sqrt(p.cs2); s0=636/p.g
        # exact cell average sine/cos for Fourier mode; first-order linearization O(eps²)
        amp=np.sinc(k*p.dx/(2*np.pi))
        q=state(s0*(1+eps*amp*np.cos(k*X)))
        out,log=run(q,z,p,t)
        exact=s0*(1+eps*amp*np.cos(k*X)*np.cos(k*c*t))
        exactu=c*eps*amp*np.sin(k*X)*np.sin(k*c*t)
        err=float(np.mean(abs(out[0]-exact))/(eps*s0))
        uerr=float(np.mean(abs(out[1]/out[0]-exactu))/(c*eps))
        rows.append(dict(n=n,density_L1=err,velocity_L1=uerr,steps=log['steps']))
    assert all(a['density_L1']>b['density_L1'] and a['velocity_L1']>b['velocity_L1'] for a,b in zip(rows,rows[1:]))
    report['linear_acoustic_convergence']=rows
    # Uniform wind solely for rotation/drag oracle: no pressure gradients.
    p=Parameters(50000,50000,f=1e-4,drag=2e-5)
    S=np.full((8,8),636/p.g); q=state(S,8.,-3.); t=5000
    out,log=run(q,np.zeros_like(S),p,t)
    ue=np.exp(-p.drag*t)*(8*np.cos(p.f*t)-3*np.sin(p.f*t))
    ve=np.exp(-p.drag*t)*(-3*np.cos(p.f*t)-8*np.sin(p.f*t))
    assert np.max(abs(out[1]/S-ue))<1e-12 and np.max(abs(out[2]/S-ve))<1e-12
    expected=(8**2+3**2)/2*(1-np.exp(-2*p.drag*t))*S.sum()*p.dx*p.dy
    assert abs(log['drag_heat']-expected)/expected<1e-12
    report['inertial_rotation_drag']={'u':float(out[1,0,0]/S[0,0]),'v':float(out[2,0,0]/S[0,0]),
       'u_exact':ue,'v_exact':ve,'heat_relative_error':abs(log['drag_heat']-expected)/expected}
    rng=np.random.default_rng(42); maxmass=maxenergy=0.; maxenergy_increase=0.
    for j in range(32):
        n=8+j%8; p=Parameters(40000,40000,temperature=rng.uniform(180,240),f=rng.uniform(-1e-4,1e-4),drag=rng.uniform(0,3e-5))
        z=rng.uniform(-1000,1000,(n,n)); s=equilibrium(z,p,rng.uniform(500,13000)/p.g)*rng.uniform(.8,1.2,z.shape)
        q=state(s,rng.uniform(-20,20,z.shape),rng.uniform(-20,20,z.shape)); out,log=run(q,z,p,2000)
        maxmass=max(maxmass,abs(out[0].sum()/q[0].sum()-1))
        scale=max(1.,abs(log['energy0']))
        maxenergy=max(maxenergy,abs(log['energy_closure'])/scale)
        maxenergy_increase=max(maxenergy_increase,log['horizontal_energy_change']/scale)
    assert maxmass<1e-13 and maxenergy<1e-12
    report['random_cases']={'count':32,'max_relative_mass_error':maxmass,'max_relative_energy_ledger_error':maxenergy,'max_positive_horizontal_energy_change_scaled':maxenergy_increase}
    return report
if __name__=='__main__': print(json.dumps(main(),indent=2))
