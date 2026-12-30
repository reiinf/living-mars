"""Finite conditional thermal/phase/uptake stand; not a new Mars model."""
import json, math
from pathlib import Path
C_W,C_I,C_S,L=4180.,2100.,850.,334000.
R_W,R_I,R_S=1000.,917.,2160.
def wt(t):
    x=-t
    assert 0<=x<=15.0 # pre-eutectic restricted range
    return (1.78*x-.0442*x*x+.000557*x*x*x)/100
def bisect(fun,a,b):
    if fun(a)>0 or fun(b)<0: raise ValueError('root bracket')
    for _ in range(53):
        m=(a+b)/2
        if fun(m)<0:a=m
        else:b=m
    return (a+b)/2
def liquidus(w,s):
    if not s:return 0.
    return bisect(lambda t:-wt(t)+s/(w+s),-15.,0.)
def enthalpy(w,s,i,t,C):
    return (C+C_W*(w-i)+C_I*i+C_S*s)*t-L*i
def state(w,s,E,C,freeze=True):
    """E measured from liquid water + salt + solid substrate at 0°C.
    Salt excluded from pure ice, no solid salt assumed. T Celsius."""
    t=E/(C+C_W*w+C_S*s)
    if w==0 or not freeze or t>=liquidus(w,s):
        i=0.
    elif s==0:
        i=min(w,-E/L)
        t=(E+L*i)/(C+C_W*(w-i)+C_I*i+C_S*s)
    else:
        def ice(t):
            f=wt(t)
            return max(0.,w-s*(1-f)/f)
        hi=liquidus(w,s)
        t=bisect(lambda t:enthalpy(w,s,ice(t),t,C)-E,-15.,hi)
        i=ice(t)
    v=(w-i)/R_W+i/R_I+s/R_S
    return dict(w=w,s=s,ice=i,liquid=w-i,t=t,v=v,wt_pct=100*s/(w-i+s) if w-i+s else 0.,E=enthalpy(w,s,i,t,C))
def experiment(site,topology='coat',Trock=-8.,C=30000.,dt=15.,hours=4.,connected=True,freeze=True,donor=True,sealed_gas=False):
    W=site['w'] if donor else 0.; S=site['s'] if donor else 0.; V=site['input']['gas']; rate=site['q26_water_1h']/3600
    Td=2.415 if site['input']['p0']<14000 else .353
    p=site['input']['p0']; pc=site['input']['pc']
    assert p-pc>=1000 and Td<=3 # vapor pressure of pure water below ~0.8 kPa at Td
    r=S/W if W else 0.
    E0=C*Trock; h=C_W*Td+r*C_S*Td
    def st(w):return state(w,w*r,E0+w*h,C,freeze)
    def g(a):
        f=a['ice']/R_I/V
        if topology=='coat':return max(0.,1-f)**2
        if topology=='parallel':return max(0.,1-f)
        if topology=='neck':return max(0.,1-f/.01)**2 # assumed vulnerable neck volume, NOT fitted
        if topology=='none':return 1.
        raise ValueError('topology')
    w=0.;peak=0.;peak_s=0.;end=0
    n=int(round(hours*3600/dt))
    for j in range(n):
        a=st(w)
        k=g(a)
        if sealed_gas:k*=max(0.,1.-p*a['v']/(max(1e-18,V-a['v'])*pc))
        step=min(W-w,dt*rate*k) if connected else 0.
        b=st(w+step)
        cap=V*pc/(p+pc) if sealed_gas else V
        if b['v']>cap:
            step=bisect(lambda x:st(w+x)['v']-cap,0.,step)
            b=st(w+step)
        w+=step
        peak=max(peak,b['ice'])
        peak_s=max(peak_s,b['wt_pct'])
        end=j+1
        if abs(b['E']-(E0+w*h))>1e-6 or b['v']>V+1e-11:raise AssertionError(b)
        if not (b['ice']>=0 and b['liquid']>=0 and w>=0 and W-w>=-1e-12):raise AssertionError(b)
        if step==0 or abs(b['v']-cap)<1e-13: break
    b=st(w); b.update(ice_peak=peak,wt_pct_peak=peak_s,remaining_water=W-w,remaining_salt=S-w*r,
        water_residual=W-(W-w+b['liquid']+b['ice']),salt_residual=S-(S-w*r+b['s']),
        thermal_residual_J=E0+W*h-(b['E']+(W-w)*h),k_ratio=g(b),pressure_liquid_guard_Pa=p-pc,
        void_m3=V-b['v'],gas_void_fraction=(V-b['v'])/V,pressure_gas_Pa=p*V/(V-b['v']) if sealed_gas else p,
        seconds=hours*3600.,steps_to_last_state=end, sealed_gas=sealed_gas)
    return b
def run():
    data=json.loads((Path(__file__).resolve().parents[2]/'Q-28/results.json').read_text())
    out={}
    for name,d in data.items():
        out[name]={}
        for typ,kw in [('coat',{}),('parallel',dict(topology='parallel')),('neck',dict(topology='neck')),('no_ice_resistance',dict(topology='none')),('no_freeze',dict(freeze=False)),('warm_rock',dict(Trock=2.415 if name=='valles' else .353)),('sealed_gas',dict(sealed_gas=True)),('disconnected',dict(connected=False)),('dry_donor',dict(donor=False)),('cold_small_capacity',dict(C=10000.))]:
            out[name][typ]={'1h':experiment(d,hours=1.,**kw),'4h':experiment(d,**kw)}
    return out
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
