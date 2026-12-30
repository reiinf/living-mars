"""Independent scalar bracketing and geometrical tests of native model."""
from model import *
from scipy.optimize import brentq
import json
rng=np.random.default_rng(58);count=0;worst=0.;worst_mass=0.;worst_pe=0.
def ck(v):
    global count
    assert v;count+=1
def check_ledger(r,total):
    global worst_mass,worst_pe
    m=max(abs(a['volume_residual_m3']) for a in r['rows']);e=max(abs(a['PE_residual_J']) for a in r['rows']);worst_mass=max(worst_mass,m);worst_pe=max(worst_pe,e)
    ck(m<1e-12*max(1.,total));ck(e<1e-5*max(1.,total));ck(np.all(r['final']>=0))
for i in range(300):
    z=rng.uniform(0,8,(1,2));A=10**rng.uniform(-1,2,(1,2));v=A*rng.uniform(0,10,(1,2));d=float(rng.uniform(.25,30));w=float(rng.uniform(.25,30));dt=10**rng.uniform(-3,4)
    g=q48.Grid(z,A,[d],w);s=Solver(g,v);a=v.ravel().copy();st=s.step(a,dt,0)
    zz=z.ravel();aa=A.ravel();vv=v.ravel();H=zz+vv/aa;src=int(np.argmax(H));dst=1-src;D=abs(H[0]-H[1]);h=H[src]-max(zz[src],zz[dst]);inv=1/aa[src]+1/aa[dst]
    if h<=0 or D==0:x=0.
    else:
        def q(x):
            hh=max(0.,h-x/aa[src]);dd=max(0.,D-x*inv)
            if not (hh>0 and dd>0): return 0.
            p=s.p;al=3*p.nu;bl=p.g*hh*hh*dd/d;cl=p.g*p.n*p.n*hh**(2/3)
            return w*hh*2*bl/(al+math.sqrt(al**2+4*bl*cl))
        upper=min(vv[src],D/inv,h*aa[src],dt*q(0.))
        x=brentq(lambda x:x-dt*q(x),0,upper,xtol=1.e-14) if upper>1.e-14 else 0.
    actual=vv[src]-a[src];worst=max(worst,abs(actual-x)/max(1.,abs(x)));ck(abs(actual-x)<3.e-10*max(1.,abs(x)));ck(abs(a.sum()-vv.sum())<1.e-13*max(1.,vv.sum()));ck(np.all(a>=0));ck(q48.state_energy(g,a)<=q48.state_energy(g,vv)+1.e-11*max(1.,q48.state_energy(g,vv)))
    # Exact first-cell reflection, same scalar face distance/width.
    gm=q48.Grid(z[:,::-1],A[:,::-1],[d],w);sm=Solver(gm,v[:,::-1]);am=v[:,::-1].ravel().copy();sm.step(am,dt,0);ck(np.allclose(am[::-1],a,rtol=1e-13,atol=1e-12))
synth={}
for name,z,v in [('dry',[[0,1,0]],[[0,0,0]]),('closed_sill',[[0,1,0]],[[.5,0,0]]),('exact_sill',[[0,1,0]],[[1,0,0]]),('perched_remote',[[0,10,5,4]],[[1,0,0,2]]),('two_sills',[[0,1,0,2,0]],[[10,0,0,0,0]]),('flat_rest',[[0,0,0]],[[1,1,1]])]:
    gg=q48.Grid.rectangular(np.array(z,float));ss=Solver(gg,np.array(v,float));total=sum(v[0]);f=ss.run(duration=60,dt=.1,record=2);b=ss.run(duration=60,dt=2,adaptive=True,tol=.03,min_dt=.025,record=2)
    for r in (f,b):check_ledger(r,total)
    if name in ('dry','closed_sill','exact_sill','flat_rest'):ck(np.array_equal(f['final'],v));ck(np.array_equal(b['final'],v))
    if name=='perched_remote':ck(f['final'][0,0]==1);ck(b['final'][0,0]==1);ck(f['final'][0,1]==0);ck(b['final'][0,1]==0)
    if name=='two_sills':ck(f['final'][0,4]>0);ck(b['final'][0,4]>0)
    imm=Solver(gg,np.array(v,float),mobile=False).run(duration=60,dt=1);ck(np.array_equal(imm['final'],v))
    synth[name]={'fixed':f['final'].tolist(),'adaptive':b['final'].tolist(),'floor_exceeded':b['floor_exceeded'],'L1_m3':float(np.abs(f['final']-b['final']).sum())}
# No diagonal leakage across missing cells; optional mobile phase.
gg=q48.Grid.rectangular(np.array([[0,0],[0,0]],float),valid=np.array([[1,0],[0,1]],bool));v=np.array([[1.,0.],[0.,0.]]);s=Solver(gg,v);ck(np.array_equal(s.run(duration=100,dt=1)['final'],v))
for invalid in [np.array([[-1.,0.],[0.,0.]]),np.array([[np.inf,0.],[0.,0.]]),np.array([[1.,1.],[0.,0.]])]:
    try:Solver(gg,invalid)
    except ValueError:ck(True)
    else:ck(False)
for args in [dict(dt=0),dict(dt=float('nan')),dict(tol=-1),dict(duration=-1),dict(min_dt=1,dt=.5),dict(record=0)]:
    try:s.run(**args)
    except ValueError:ck(True)
    else:ck(False)
# C ABI guard: reject malformed public inputs without entering native code.
for bad,dt,parity in [(np.ones(1),1.,0),(np.ones(4,dtype=np.float32),1.,0),(np.array([np.nan,0,0,0]),1.,0),(v.ravel().copy(),float('nan'),0),(v.ravel().copy(),1.,-1),(np.array([5.,0,0,0]),1.,0)]:
    try:s.step(bad,dt,parity)
    except ValueError:ck(True)
    else:ck(False)
g_bad=q48.Grid.rectangular(np.zeros((1,2)));g_bad.colors[0]=(np.array([0]),np.array([99]),np.array([1.]),np.array([1.]))
try:Solver(g_bad,[1.,0.])
except ValueError:ck(True)
else:ck(False)
g_bad=q48.Grid.rectangular(np.zeros((1,3)));g_bad.colors[0]=(np.array([0]),np.array([2]),np.array([1.]),np.array([1.]))
try:Solver(g_bad,[1.,0.,0.])
except ValueError:ck(True)
else:ck(False)
res=dict(assertions=count,random_pairs=300,max_normalized_transfer_error=worst,max_synthetic_mass_residual_m3=worst_mass,max_synthetic_PE_residual_J=float(worst_pe),synthetic=synth);(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n');print(res)
