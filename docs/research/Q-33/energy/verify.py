import json,numpy as np
from model import *
from riemann import solve
def acoustic(n,work=True):
    L=1e6;p=Params(L/n);x=(np.arange(n)+.5)*p.dx
    a=1e-4;s0=636/p.g;T0=210.; c=np.sqrt(p.gamma*p.R*T0); t=L/(4*c)
    U=state(s0,0.,T0*(1+a*np.cos(2*np.pi*x/L)),p)
    V,_=integrate(U,p,t,work=work)
    # Linear acoustic velocity at phase pi/2; cell-average amplitude
    ua=a*p.R*T0/c*np.sin(2*np.pi*x/L)*np.sinc(1/n)
    return float(np.mean(abs(variables(V,p)[1]-ua))/(a*p.R*T0/c))
def shock(n):
    L=1e6;p=Params(L/n);x=(np.arange(n)+.5)*p.dx
    U=state(np.where(x<L/2,170.,21.25),0,np.where(x<L/2,240.,192.),p)
    V,d=integrate(U,p,200.)
    b,z=ledger(U,p),ledger(V,p)
    return V,dict(steps=d['steps'],min_sigma=d['mins'],min_T=d['minT'],mass_rel=float(abs(z[0]-b[0])/b[0]),energy_rel=float(abs((z[2:]-b[2:]).sum())/b[2:].sum()),momentum_abs=float(abs(z[1]-b[1])))
if __name__=="__main__":
 a=[acoustic(n) for n in (32,64,128,256)]
 assert all(x>y for x,y in zip(a,a[1:])); assert acoustic(256,False)>a[-1]
 fine,_=shock(1024)
 sr=[]
 for n in (64,128,256,512):
    v,r=shock(n); match=fine.reshape(3,n,-1).mean(axis=-1);r["density_L1_vs_1024"]=float(np.mean(abs(v[0]-match[0])))
    x=(np.arange(n)+.5)*1e6/n-500000
    left=(170.,0.,170*188.9*240);right=(21.25,0.,21.25*188.9*192)
    exact,ps,us=solve(x,200,left,right,Params(1).gamma)
    mask=abs(x)<250000
    r["density_L1_vs_exact_central_kg_m2"]=float(np.mean(abs(v[0,mask]-exact[0,mask])));sr.append(r)
 assert all(r["mass_rel"]<1e-13 and r["energy_rel"]<1e-13 for r in sr)
 assert all(x["density_L1_vs_1024"]>y["density_L1_vs_1024"] for x,y in zip(sr,sr[1:]))
 assert all(x["density_L1_vs_exact_central_kg_m2"]>y["density_L1_vs_exact_central_kg_m2"] for x,y in zip(sr,sr[1:]))
 p=Params(20000);u=state(np.full(50,170.),0,210.,p);v,_=integrate(u,p,10000.);assert np.array_equal(u,v)
 rng=np.random.default_rng(42);errs=[]
 for i in range(25):
    n=48;p=Params(1000000/n)
    u=state(rng.uniform(40,200,n),rng.uniform(-20,20,n),rng.uniform(170,270,n),p)
    rng_q=rng.uniform(-30,60,n)
    v,d=integrate(u,p,300.,lambda t:rng_q)
    b,z=ledger(u,p),ledger(v,p)
    errs.append([abs(z[0]-b[0])/b[0],abs(z[1]-b[1])/max(1,np.sum(abs(u[1]))*p.dx),abs((z[2:]-b[2:]).sum()-d["heat_J_per_m"])/b[2:].sum()])
 maxima=np.max(errs,axis=0);assert np.max(maxima)<1e-13
 print(json.dumps(dict(acoustic_normalized_L1=a,acoustic_no_pressure_work_256=acoustic(256,False),shock=sr,exact_shock_star_Pi_N_m=ps,exact_shock_star_velocity=us,uniform_exact=True,random_cases=25,max_relative_mass_momentum_energy=maxima.tolist()),indent=2))
