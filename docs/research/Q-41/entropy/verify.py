"""Independent actual-RHS and full-step entropy tests; reproducible with BLAS=1."""
from entropy_core import *
from dataclasses import replace
import json,time
P=Parameters();SOL=88775.
rng=np.random.default_rng(20270102)
def deltaS(q,out,z,m,p):
    s,u,T,_=vars(q,p,z);ss,uu,TT,_=vars(out,p,z)
    dS=(ss-s)*(p.cp*np.log(T)-p.R*np.log(s))+ss*(p.cp*np.log1p((TT-T)/T)-p.R*np.log1p((ss-s)/s))
    return float(np.sum(m.area.astype(np.longdouble)*dS.astype(np.longdouble))/(m.area@s))
def direct_rate(q,rhs,z,m,p):
    # Derivative in original tangent variables, independent from Operator.last.
    s,u,T,_=vars(q,p,z);a=m.area.astype(np.longdouble)
    vs=p.cp*np.log(T)-p.R*np.log(s)-p.cp-p.R+(.5*np.sum(u*u,axis=1)-p.g*z)/T
    # Long-double accumulation; direct dot product of actual derivative.
    v=np.column_stack((vs,-u/T[:,None],1/T)).astype(np.longdouble)
    return float(np.sum(a*np.sum(v*rhs.astype(np.longdouble),axis=1)))
def scatter(F,m):
    x=np.zeros(m.n);np.add.at(x,m.l,-F);np.add.at(x,m.r,F);return x/m.area
class Ledger:
    def __init__(self):self.err=np.zeros(6);self.count=0;self.negative=0;self.min_step=0.;self.max_step=0.
    def flux(self,*,old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh,
             energy_flux1,energy_flux2,heat1,heat2,old_energy,stage1_energy,final_energy):
        self.count+=1
        s1=old_sigma+dt*scatter(mass_flux1,mesh)
        s2=.5*(old_sigma+s1+dt*scatter(mass_flux2,mesh))
        E1=old_energy+dt*(scatter(energy_flux1,mesh)+heat1)
        E2=.5*(old_energy+E1+dt*(scatter(energy_flux2,mesh)+heat2))
        for k,(a,b) in enumerate([(s1,stage1_sigma),(s2,final_sigma),(E1,stage1_energy),(E2,final_energy)]):
            self.err[k]=max(self.err[k],np.max(abs(a-b))/np.max(abs(b)))
    def j(self,*,old_j,stage1_j,final_j,drag_j1,drag_j2,j_flux1,j_flux2,j_source1,j_source2,dt,mesh):
        j1=old_j+drag_j1+dt*(scatter(j_flux1,mesh)+j_source1)
        j2=.5*(old_j+drag_j1+j1+dt*(scatter(j_flux2,mesh)+j_source2))+drag_j2
        for k,(a,b) in enumerate([(j1,stage1_j),(j2,final_j)],4):
            self.err[k]=max(self.err[k],np.max(abs(a-b))/max(1,np.max(abs(b))))
    def entropy(self,*,old,stage1,final,diagnostics1,diagnostics2,dt,mesh):
        d=deltaS(old,final,np.zeros(mesh.n),mesh,P)
        self.min_step=min(self.min_step,d);self.max_step=max(self.max_step,d);self.negative+=int(d<-1e-10)
    def data(self):return dict(callbacks=self.count,stage_errors=self.err.tolist(),negative_full_steps=self.negative,min_full_step_entropy=self.min_step,max_full_step_entropy=self.max_step)
def check_op(q,m,p,high,quad=8,z=None):
    if z is None:z=np.zeros(m.n)
    op=Operator(m,high,quad);rhs,_,_=op.calc(q,z,p)
    direct=direct_rate(q,rhs,z,m,p)
    d=op.last.copy();d['direct_entropy_rate']=direct
    d['direct_identity_relative']=(direct-d['pair_entropy_rate'])/max(d['entropy_scale'],1.)
    d['direct_pair_relative']=abs(direct-d['pair_entropy_rate'])/max(abs(d['pair_entropy_rate']),1.)
    d['rhs_max']=np.max(abs(rhs),axis=0).tolist()
    assert abs(d['direct_identity_relative'])<5e-13
    assert d['minimum_face_margin_relative']>-5e-13
    return d

families=[]
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n)
    for U,T in [(20,210),(-8,190),(35,235),(0,210)]:
        q=equilibrium(m,P,U,T)
        for high in (False,True):
            d=check_op(q,m,P,high)
            out,l=run(q,z,m,P,3600,high_order=high)
            ss,uu,TT,_=vars(out,P,z);s,u,t,_=vars(q,P,z)
            wind=float(np.sqrt(m.area@np.sum((uu-u)**2,axis=1)/m.area.sum()))
            assert wind<1e-8 and max(abs(ss-s))<1e-8 and max(abs(TT-t))<1e-8
            families.append(dict(cells=m.n,U=U,T=T,high_order=high,wind_rms=wind,
                                 delta_sigma=float(max(abs(ss-s))),delta_T=float(max(abs(TT-t))),
                                 deltaS=deltaS(q,out,z,m,P),instant=d,**l))
# Longer stationary comparison on 320 (one sol both variants).
long=[]
m=Mesh(2);z=np.zeros(m.n);q=equilibrium(m,P,20,210)
for high in (False,True):
    t0=time.process_time();out,l=run(q,z,m,P,SOL,high_order=high)
    u=vars(q,P,z)[1];uu=vars(out,P,z)[1]
    wind=float(np.sqrt(m.area@np.sum((uu-u)**2,axis=1)/m.area.sum()))
    assert wind<1e-8
    long.append(dict(cells=m.n,high_order=high,wind_rms=wind,cpu_s=time.process_time()-t0,deltaS=deltaS(q,out,z,m,P),**l))
# Strong random fields: independent direct-RHS and staged forward controls.
strong=[];fail=[]
for lv,num in [(1,12),(2,6)]:
    m=Mesh(lv);z=np.zeros(m.n)
    for i in range(num):
        s=170*np.exp(rng.uniform(-1.5,1.5,m.n));T=rng.uniform(140,310,m.n)
        u=rng.normal(0,35,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
        q=state(s,T,m,P,u)
        for high in (False,True):
            try:
                d=check_op(q,m,P,high)
                led=Ledger();out,l=run(q,z,m,P,1800,high_order=high,on_flux=led.flux,on_jflux=led.j,on_entropy=led.entropy)
                strong.append(dict(cells=m.n,i=i,high_order=high,instant=d,deltaS=deltaS(q,out,z,m,P),**l,ledger=led.data()))
                assert max(led.err)<1e-12
            except (ValueError,RuntimeError) as e:
                fail.append(dict(cells=m.n,i=i,high_order=high,error=str(e)))
# New smooth near-equilibrium perturbations; deliberately independent of Q39 seeds.
def draw(m,rng):
    U=rng.uniform(-40,40);T=rng.uniform(180,240);q=equilibrium(m,P,U,T)
    scale=10**rng.uniform(-3,0);s,u,TT,_=vars(q,P)
    a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3);x=m.xyz
    s2=s*np.exp(scale*.08*(x@a));T2=TT+scale*8*(x@c)
    vec=np.cross(v,x)+np.cross(np.cross(c,x),x)
    return state(s2,T2,m,P,u+scale*8*vec),dict(U=U,T=T,scale=scale)
smooth=[]
for lv,num in [(1,16),(2,10),(3,4)]:
    m=Mesh(lv);z=np.zeros(m.n)
    for i in range(num):
        q,params=draw(m,rng)
        for high in (False,True):
            try:
                d=check_op(q,m,P,high)
                led=Ledger();out,l=run(q,z,m,P,3600,high_order=high,on_flux=led.flux,on_jflux=led.j,on_entropy=led.entropy)
                smooth.append(dict(cells=m.n,i=i,high_order=high,params=params,instant=d,deltaS=deltaS(q,out,z,m,P),**l,ledger=led.data()))
                assert max(led.err)<1e-12
            except (ValueError,RuntimeError) as e:
                fail.append(dict(cells=m.n,i=i,kind='smooth',high_order=high,error=str(e)))
# The two known Q39 counterexamples, no tuning.
counter=[]
m=Mesh(1);z=np.zeros(m.n);r0=np.random.default_rng(20261230)
# Reproduce precisely root Q39 distribution, not new draw parameters.
for i in range(9):
    U=r0.uniform(-35,35);T=r0.uniform(185,230);q=equilibrium(m,P,U,T)
    scale=10**r0.uniform(-3,0);s,u,TT,_=vars(q,P)
    a=r0.normal(size=3);v=r0.normal(size=3);c=r0.normal(size=3);x=m.xyz
    q=state(s*np.exp(scale*.08*(x@a)),TT+scale*8*(x@c),m,P,u+scale*8*(np.cross(v,x)+np.cross(np.cross(c,x),x)))
for high in (False,True):
    out,l=run(q,z,m,P,3600,high_order=high);counter.append(dict(case='Q39_root_80',high_order=high,deltaS=deltaS(q,out,z,m,P),**l))
m=Mesh(3);z=np.zeros(m.n);s,u,T,_=vars(equilibrium(m,P,20,210),P);q=state(s*(1+.01*m.xyz[:,0]),T,m,P,u)
for high in (False,True):
    out,l=run(q,z,m,P,3600,high_order=high);counter.append(dict(case='Q39_pressure_1280',high_order=high,deltaS=deltaS(q,out,z,m,P),**l))
# Acoustic l=1, no rotation; compare to Q37/Q39 archived values.
acoustic=[];p=replace(P,rotation=0.)
for lv in [1,2,3]:
    m=Mesh(lv);z=np.zeros(m.n);x=m.xyz[:,0];s0=636/p.g;T0=210.;ep=1e-5
    c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
    grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
    sex=s0*(1+ep*x*np.cos(omega*seconds));uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
    Tex=T0*(1+(p.gamma-1)*ep*x*np.cos(omega*seconds));s=s0*(1+ep*x)
    q=state(s,T0*(s/s0)**(p.gamma-1),m,p)
    for high in (False,True):
        t0=time.process_time();out,l=run(q,z,m,p,seconds,high_order=high)
        ss,u,TT,_=vars(out,p,z)
        acoustic.append(dict(cells=m.n,high_order=high,cpu_s=time.process_time()-t0,
            sigma_L1=float(m.area@abs(ss-sex)/(m.area@abs(sex-s0))),wind_L1=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),
            temperature_L1=float(m.area@abs(TT-Tex)/(m.area@abs(Tex-T0))),deltaS=deltaS(q,out,z,m,p),**l))
# Explicit source/drag ledger (dry entropy edge proof excludes heat/drag).
m=Mesh(1);z=np.zeros(m.n);p=replace(P,drag=2e-5);q=equilibrium(m,p,20,210)
Q0=11*m.xyz[:,0]+4;Qd=2*m.xyz[:,1]/1800;led=Ledger()
out,l=run(q,z,m,p,1800,heat=lambda t:Q0+Qd*t,on_flux=led.flux,on_jflux=led.j)
analytic=float(m.area@(Q0*1800+Qd*1800**2/2))
assert abs(l['heat_J']-analytic)/max(1,abs(analytic))<1e-12 and max(led.err)<1e-12
print(json.dumps(dict(families=families,long=long,strong=strong,smooth=smooth,failures=fail,counter=counter,
                      acoustic=acoustic,heat_drag=dict(**l,ledger=led.data())),indent=2))
