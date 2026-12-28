"""Independent exact-solutions comparison against a supplied separate implementation.
Pass --solver ../model/ice_front.py from the thermal folder; output contains no paths.
"""
import argparse, importlib.util, json, sys
from hashlib import sha256
from pathlib import Path
from oracle import slab_series, rhoice, transport, dm

def load(p):
    s=importlib.util.spec_from_file_location('q20_crossed_model',p)
    m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m);return m

def run(p):
    m=load(p)
    L,phi,D,T=.05,.42,.00047,250.; rho_s=rhoice(T); timeunit=phi*L*L/D; fluxunit=D*rho_s/L; massunit=phi*L*rho_s
    out=[]
    for fo in (.05,.25):
        exact=slab_series(fo); levels=[]
        for n in (10,20,40):
            c=m.Column(m=.01,cap=.02,L=L,phi=phi,D=D,T=T,rho=[0.]*n,H=None,air_rho=0.)
            N=int(round(fo*10*n*n)); dt=fo*timeunit/N; init=c.inventory()
            for i in range(N): st=c.step(dt)
            obs=dict(flux_in=st['front_kg_m2']/dt/fluxunit,flux_out=st['upper_kg_m2']/dt/fluxunit,
                     M_in=(.01-c.m)/massunit,M_out=c.out/massunit,M_stored=c.vapor_in_pores()/massunit)
            levels.append(dict(n=n,steps=N,max_flux_abs=max(abs(obs[k]-exact[k]) for k in ('flux_in','flux_out')),
                        max_mass_abs=max(abs(obs[k]-exact[k]) for k in ('M_in','M_out','M_stored')),
                        inventory_error_kg_m2=c.inventory()-init,upper_abs_kg_m2=c.out,basal_abs_kg_m2=.01-c.m,
                        expected=exact if n==40 else None,obtained=obs if n==40 else None))
        out.append(dict(Fo=fo,levels=levels))
    # Match the gas reference (otherwise 25.933 vs 26.4 cm²/s is a normal calibration convention).
    pairs=[(t,p,r,transport(t,p,r,.42,1.8),m.capillary_D(t,p,r,.42,1.8,d_free_ref=dm(m.TREF,m.PREF)))
           for t in (190.,250.,260.) for p in (294.,600.,5000.,20000.) for r in (1e-6,1e-5,1e-4)]
    frac=max(abs(a-b)/a for t,p,r,a,b in pairs)
    # Heat = transferred phase enthalpy in the separate maintained-T, open model,
    # not internal energy of the closed-volume calorimeter. Sealed = no diffusive transfer.
    ctl=m.Column(m=.01,cap=.02,L=L,phi=phi,D=0.,T=T,rho=[0.]*8,H=.12,air_rho=0.);init=ctl.inventory(); ctl.step(10.)
    cap=m.Column(m=.01,cap=.02,L=L,phi=phi,D=D,T=T,rho=[0.]*8,H=.12,air_rho=0.);mi=cap.inventory(); one=cap.step(100.,heat_in=.003)
    return dict(note='Exact Fourier slab vs independently authored implicit finite volume Column. Experiments not calibrated by these tests.',
             source_sha256=sha256(p.read_bytes()).hexdigest(),series_comparisons=out,common_D_relative_error=frac,
             closed_model_heat_limited=dict(imposed_T_K=T,heat_J_m2=one['heat_J_m2'],limit_J_m2=.003,water_residual_kg_m2=cap.inventory()-mi),
             sealed_error_kg_m2=ctl.inventory()-init)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--solver',required=True,type=Path);a.add_argument('--output',type=Path);v=a.parse_args();
    s=json.dumps(run(v.solver),indent=2,sort_keys=True,allow_nan=False)+'\n'
    if v.output:v.output.write_text(s)
    else:print(s,end='')
