import json
from model import *
def scenario(dt,kind='normal',reverse=False):
    g=Gas.new(2.,600.,.3,40.,245.)
    if kind=='dry':g=Gas.new(2.,0.,0.,640.,245.)
    active=0. if kind=='isolated' else 1.
    b=[newnode('brine-warm','brine',273.8,.12,.004,.0002,cap=3000.,kw=active*1.e-10,lc=active*.001),
       newnode('brine-cold','brine',269.8,.18,.009,.00001,cap=3000.,kw=active*1.e-10,lc=active*.001)]
    if kind=='slab':
        b[0].slab=q38.Slab(.1,.039,1.5e6,12,dt,-5.)
        b[1].slab=q38.Slab(.01,.039,1.5e6,12,dt,3.)
    f=newnode('frost','frost',200.,.001,cap=500.,kw=active*(1.e-5 if kind=='stiff' else 1.e-7))
    a=newnode('adsorption','ads',235.,0.,cap=500.,drykg=.025,la=active*.001)
    if kind=='dry':b=[newnode('dry-frost','frost',220.,0.,cap=500.,kw=1.e-5),newnode('dry-ads','ads',235.,0.,cap=500.,drykg=.025,la=.001)];return g,b
    if kind=='isolated':return g,b+[f,a]
    return g,(b+[f,a])[::-1] if reverse else b+[f,a]
def trial(dt,kind='normal',reverse=False,split='exchange-first',mode='simultaneous',seconds=600.):
    g,ns=scenario(dt,kind,reverse)
    e=[(0,1,.00004,.1)] if kind=='network' else None
    if kind=='slab':e=None
    return run(g,ns,dt,seconds,split=split,mode=mode,edges=e)
def competition(reverse=False,mode='simultaneous'):
    g=Gas.new(1.e-5,600.,0.,64000.,260.)
    a=newnode('a','brine',273.8,.12,.004,0.,cap=3000.,lc=.1)
    b=newnode('b','brine',273.8,.24,.008,0.,cap=3000.,lc=.1)
    return run(g,[b,a] if reverse else [a,b],20.,20.,mode=mode)
def desorb():
    g=Gas.new(2.,600.,.01,40.,245.)
    a=newnode('loaded-ads','ads',235.,1.e-5,cap=500.,drykg=.025,la=.001)
    f=newnode('warm-frost','frost',205.,.001,cap=500.,kw=1.e-8)
    return run(g,[a,f],10.,100.)
def main():
    out={}
    for kind in ('normal','slab','network'):
        out[kind]={f'{dt}-{split}':trial(dt,kind,split=split) for dt in (60.,30.,15.,7.5) for split in ('exchange-first','conduction-first')}
    out['stiff']={str(dt):trial(dt,'stiff') for dt in (60.,30.,15.,7.5,3.75,1.875,.9375,.46875)}
    out['isolated']=trial(30.,'isolated');out['dry']=trial(30.,'dry')
    out['reverse']=trial(30.,reverse=True)
    out['sequential']={m:trial(30.,mode=m) for m in ('forward','reverse')}
    out['competition']={k:competition(reverse,mode) for k,reverse,mode in [('sim',False,'simultaneous'),('sim_reverse',True,'simultaneous'),('seq',False,'forward'),('seq_reverse',True,'forward')]}
    out['desorb']=desorb()
    return out
if __name__=='__main__':
    r=main();print(json.dumps(r,indent=2))
