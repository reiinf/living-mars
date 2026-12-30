"""Reproducible checks of geometry and algebra."""
import importlib.util,sys,json
from pathlib import Path
import numpy as np
from model import *
HERE=Path(__file__).resolve().parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
# Q35 published geometry, independent of recovered Q37 core
core=load('q35_core_forcing',HERE.parents[1]/'Q-35'/'energy-sphere'/'model.py')
p=core.Parameters();rng=np.random.default_rng(20261230);r={};geometry={}
for lev in (0,1,2,3,4):
    m=core.Mesh(lev); errs=[]
    for ls in (0,90,180,251,270):
        for phi in np.arange(0,360,15):
            sn,S,_=sun(0,ls,phi)
            est=m.area@flux(m.xyz,0,Forcing(),ls,phi)/(np.pi*m.radius**2*S)
            errs.append(abs(est-1))
    geometry[str(m.n)]={'max_relative':max(errs),'rms_relative':float(np.sqrt(np.mean(np.array(errs)**2)))}
assert geometry['5120']['max_relative']<.001
assert geometry['1280']['max_relative']<geometry['80']['max_relative']
r['solar_geometry_120_directions']=geometry
r['peri_aphelion_Wm2']=[sun(0,251)[1],sun(0,71)[1]]
assert abs(sun(0,251)[1]-S0/(1-E)**2)<1e-10
assert abs(sun(0,71)[1]-S0/(1+E)**2)<1e-10
assert abs(sun(YEAR,251)[2]-251)<1e-8
f=Forcing();xyz=np.array([[1.,0,0],[-1.,0,0],[0.,0.,1.],[0.,0.,-1.]])
assert list(flux(xyz,0,f,270))[1:3]==[0,0]
assert flux(xyz,0,f,270)[3]>0
f=Forcing(absorptivity=0,sw_air=0,sensible=0,solar=0)
m=core.Mesh(1);q=core.state(636/p.g,210,m,p);s=np.full(m.n,210*f.surface_capacity)
qq,ss,L=source(q,s,m.xyz,p.cp,0,1000,f)
assert np.array_equal(qq,q);assert np.all(ss<s);assert np.all(L['incident']==0)
assert np.max(abs(ss-s+L['OLR']))<1e-7
for i in range(400):
    ts,ta=rng.uniform(100,400,(2,10));inc=rng.uniform(0,800,10)
    f=Forcing(albedo=rng.uniform(),absorptivity=rng.uniform(),sw_air=rng.uniform(),sensible=rng.uniform(0,3))
    F,A,G,B,O,R,H=tendencies(ts,ta,inc,f)
    assert np.max(abs(G+B+R-inc))<1e-10
    assert np.max(abs(F+A-(G+B-O)))<1e-10
    assert np.all(H*(ts-ta)>=0)
    assert np.all((R>=0)&(O>=0)&(G>=0)&(B>=0))
    assert np.max(abs((G+f.absorptivity*SIGMA*ta**4-SIGMA*ts**4-H)-F))<1e-10
max_energy=0;max_sw=0; minT=1e9
for i in range(24):
    f=Forcing(surface_capacity=rng.uniform(2e4,8e4),albedo=rng.uniform(),absorptivity=rng.uniform(),sw_air=rng.uniform(),sensible=rng.uniform(0,2))
    q=core.state(rng.uniform(2,240,m.n),rng.uniform(130,320,m.n),m,p)
    s=rng.uniform(130,320,m.n)*f.surface_capacity
    qq,ss,L=source(q,s,m.xyz,p.cp,0,rng.uniform(0,2*SOL),f,ls0=rng.uniform(0,360))
    assert np.array_equal(qq[:,:4],q[:,:4])
    residual=qq[:,4]-q[:,4]+ss-s-L['surfaceSW']-L['airSW']+L['OLR']
    max_energy=max(max_energy,float(np.max(abs(residual))))
    max_sw=max(max_sw,float(np.max(abs(L['incident']-L['surfaceSW']-L['airSW']-L['reflectedSW']))))
    minT=min(minT,float(min((ss/f.surface_capacity).min(),core.vars(qq,p)[2].min())))
assert max_energy<1e-5 and max_sw<1e-5 and minT>0
r['random_24_runs']={'max_energy_abs_Jm2':max_energy,'max_shortwave_abs_Jm2':max_sw,'minimum_kelvin':minT}
q=core.state(636/p.g,210,m,p);s=np.full(m.n,210*40000.);out=[]
for h in (480,240,120,60,30):
    qq,ss,L=source(q,s,m.xyz,p.cp,0,SOL,Forcing(dt_max=h),90)
    out.append(np.r_[ss/40000.,core.vars(qq,p)[2]])
r['dt_vs30_RMS_K']={str(h):float(np.sqrt(np.mean((v-out[-1])**2))) for h,v in zip((480,240,120,60,30),out)}
assert r['dt_vs30_RMS_K']['60']<r['dt_vs30_RMS_K']['120']<r['dt_vs30_RMS_K']['240']<r['dt_vs30_RMS_K']['480']
(HERE/'verification.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
