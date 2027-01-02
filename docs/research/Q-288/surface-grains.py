"""Finite reactive grain rows + explicit exterior film, Q288.
Conditional physical geometry; exact Q279/Q262 source; no IX calibration.
"""
import argparse, dataclasses, hashlib, importlib.util, json, math, pathlib, sys
from dataclasses import dataclass
import numpy as np
from scipy.linalg import solve_banded
HERE=pathlib.Path(__file__).resolve().parent
Q279=HERE.parent/'Q-279/pore-grains.py'
SPEC=importlib.util.spec_from_file_location('q279',Q279); q279=importlib.util.module_from_spec(SPEC);sys.modules[SPEC.name]=q279; SPEC.loader.exec_module(q279)
assert hashlib.sha256(Q279.read_bytes()).hexdigest()=='6b3ac8c7f080167554fc3ef9b155cb555cf7be80f7e0e5a43181cf1aac60608b'
M0=q279.M0; DAY=q279.DAY; G=q279.G; R=q279.R; MW=q279.MW; PHI=q279.PHI; S=q279.CAP_PER_VOLUME
@dataclass(frozen=True)
class Case:
    name:str
    rg:float=100e-6
    rp:float=10e-6
    capDepth:float=.002
    depth:float=.03
    area:float=1.
    ks:float=1e-3
    Dprod:float=math.inf
    exteriorContact:float=.0
    exteriorFilm:float=10e-6
    radialFilmFrac:float=.1
    liquidD:float=1e-9
    liquidK:float=.03
    shellFrac:float=0.
    thaw:bool=True
    capReactive:bool=True
    def validate(self):
        count=self.capDepth/(2*self.rg)
        assert count>=1 and abs(count-round(count))<1e-10
        assert 0<self.capDepth<self.depth and self.rp>0
        assert 0<self.area<=1 and 0<=self.exteriorContact<=1
        assert self.ks>=0 and self.Dprod>0 and 0<=self.shellFrac<1
        assert self.exteriorFilm>0 and self.liquidD>0 and self.liquidK>0
        assert 0<=self.radialFilmFrac and (1-PHI)*((1+self.radialFilmFrac)**3-1)<=PHI+1e-15
        if not self.capReactive:assert self.exteriorContact==0

class Model:
    def __init__(self,C,sub=1,bulk=24,film=1):
        C.validate()
        assert sub%2==1 and sub>0 and bulk>0 and film>0
        self.C=C; self.sub=sub; self.bulk=bulk;self.nrow=round(C.capDepth/(2*C.rg))
        self.rowLength=2*C.rg; self.rowSub=self.nrow*sub
        self.nf=film if C.exteriorContact else 0
        self.ai=self.nf; self.pi=self.ai+1
        self.dz=np.r_[np.full(self.rowSub,self.rowLength/sub),np.full(bulk,(C.depth-C.capDepth)/bulk)]
        self.n=self.pi+len(self.dz);self.r=C.rg;self.r0=self.r*(1-C.shellFrac)
        self.center=self.pi+np.arange(self.nrow)*sub+sub//2
        self.outerArea=C.area*(1-PHI)*C.exteriorContact
        self.Vgrain=4*math.pi*C.rg**3/3
        self.Nrow=C.area*(1-PHI)*self.rowLength/self.Vgrain
        # Projected solid area allows N_exp=A/(pi*r^2) spheres, each
        # exposing one hemisphere of an independent radial sector.
        # Subtract exactly that reactive volume from first row interior.
        self.Nexp=self.outerArea/(math.pi*C.rg*C.rg)
        self.Next=self.Nexp/2
        self.N=np.zeros(self.n)
        if C.capReactive:self.N[self.center]=self.Nrow
        self.N[self.center[0]]-=self.Next
        self.N[self.pi+self.rowSub:]=C.area*(1-PHI)*self.dz[self.rowSub:]/self.Vgrain
        if self.nf:self.N[0]=self.Next
        assert self.Next<=self.Nrow/3*(1+1e-14)
        self.cap=self.N*q279.CAP_PER_KG*q279.RHO_SOLID*(4*math.pi/3)*self.r0**3
        self.rf=np.zeros(self.n)
        # Liquid shell is a subset of pore volume, not extra water. Its
        # quasi-steady radial gradient is represented by a physical resistor;
        # dissolved stock approximated at the axial voxel concentration.
        self.radialThickness=C.radialFilmFrac*C.rg
        self.radialVolume=self.N[self.center]*4*math.pi/3*((C.rg+self.radialThickness)**3-C.rg**3)
        assert np.all(self.radialVolume<=C.area*PHI*self.rowLength+1e-15)
        valid=self.N[self.center]>0
        self.rf[self.center[valid]]=(1/C.rg-1/(C.rg+self.radialThickness))/(4*math.pi*self.N[self.center[valid]]*C.liquidD*C.liquidK)
        if self.nf:
            # Innermost half film cell -> grain reaction interface.
            self.rf[0]=C.exteriorFilm/(2*self.nf*self.outerArea*C.liquidD*C.liquidK)
        self.totalCap= S*C.area*(C.depth-(0 if C.capReactive else C.capDepth))*(1-C.shellFrac)**3
        assert abs(self.cap.sum()-self.totalCap)<1e-13
        assert abs(self.dz.sum()-C.depth)<1e-15
        assert self.outerArea<=C.area*(1-PHI)+1e-15
    def geometry(self,t,air,thawed):
        C=self.C; T,P,p,ca=q279.air_props(t,max(air,0.))
        vol=np.zeros(self.n); g=np.zeros(self.n-1)
        if self.nf and thawed:
            dx=C.exteriorFilm/self.nf
            c=self.outerArea*C.liquidK*C.liquidD/dx
            vol[:self.nf]=self.outerArea*dx*C.liquidK
            g[:self.nf-1]=c
            g[self.nf-1]=2*c
        d=np.zeros(len(self.dz))
        if thawed:
            vol[self.pi:self.pi+self.rowSub]=C.area*PHI*self.dz[:self.rowSub]*C.liquidK
            d[:self.rowSub]=PHI/q279.TAU*C.liquidD*C.liquidK
        vol[self.pi+self.rowSub:]=C.area*PHI*self.dz[self.rowSub:]
        d[self.rowSub:]=PHI/q279.TAU*q279.dry_D(T,P,C.rp)
        if d[0]>0:g[self.ai]=C.area/(self.dz[0]/(2*d[0]))
        good=(d[:-1]>0)&(d[1:]>0)
        g[self.pi:][good]=C.area/(self.dz[:-1][good]/(2*d[:-1][good])+self.dz[1:][good]/(2*d[1:][good]))
        return vol,g,ca,T
    def conductance(self,B,accessible):
        C=self.C; rate=np.zeros(self.n)
        if C.ks==0:return rate
        rem=np.maximum(0.,1-np.divide(B,self.cap,out=np.ones_like(B),where=self.cap>0))
        rr=self.r0*np.cbrt(rem)
        ok=(rr>0)&(self.N>0)&accessible
        r=rr[ok]; N=self.N[ok]
        rs=1/(C.ks*r*r)
        if math.isfinite(C.Dprod):rs+=(self.r-r)/(r*self.r*C.Dprod)
        rate[ok]=1/(self.rf[ok]+rs/(4*math.pi*N))
        return rate
    def dose(self,old,c,h,accessible):
        C=self.C
        if C.ks==0:return np.zeros(self.n),np.zeros(self.n)
        u0=np.cbrt(np.maximum(0.,1-np.divide(old,self.cap,out=np.ones_like(old),where=self.cap>0)))
        alpha=np.divide(3*self.cap,4*math.pi*self.N,out=np.zeros(self.n),where=self.N>0)
        A=1/(C.ks*self.r0*self.r0)
        B=0. if math.isinf(C.Dprod) else 1/(self.r0*C.Dprod)
        D=0. if math.isinf(C.Dprod) else 1/(self.r*C.Dprod)
        target=np.maximum(c,0)*h
        def inc(v):return self.cap*v*(3*u0*u0-3*u0*v+v*v)
        def fun(v):
            return alpha*v*(A+u0*(B-D*u0)+v*(D*u0-B/2)-D*v*v/3)+self.rf*inc(v)
        capDose=fun(u0)
        hit=(self.N>0)&accessible&(target>=capDose)
        active=(self.N>0)&accessible&(u0>0)&(target<capDose)&(target>0)
        v=np.where(hit,u0,0.)
        den=alpha*(A+u0*(B-D*u0))+self.rf*(3*self.cap*u0*u0)
        v[active]=np.clip(target[active]/den[active],0,u0[active])
        lo=np.zeros(self.n);hi=u0.copy()
        for it in range(28):
            err=fun(v)-target
            active&=np.abs(err)>1e-12*np.maximum(target,1e-300)
            if not np.any(active):break
            lo=np.where(active&(err<0),v,lo); hi=np.where(active&(err>=0),v,hi)
            u=u0-v
            slope=alpha*(A+u*(B-D*u))+self.rf*(3*self.cap*u*u)
            new=v-np.divide(err,slope,out=np.zeros_like(v),where=slope>0)
            bad=(new<=lo)|(new>=hi)|~np.isfinite(new)
            v=np.where(active,np.where(bad,(lo+hi)/2,new),v)
        if np.any(active):
            for it in range(48):
                v=np.where(active,(lo+hi)/2,v)
                err=fun(v)-target
                lo=np.where(active&(err<0),v,lo); hi=np.where(active&(err>=0),v,hi)
            assert np.all(np.abs(fun(v)[active]-target[active])<=1e-8*target[active]+1e-20)
        delta=np.minimum(np.maximum(0.,self.cap-old),inc(v))
        return delta,h*self.conductance(old+delta,accessible)
    def step(self,t,h,m,b,thawed):
        C=self.C; ds=h*DAY; ai=self.ai
        oldAir=m[ai]; V,g,ca,T=self.geometry(t+h,oldAir,thawed)
        blocked=(V==0);blocked[ai]=False
        accessible=V>0
        om=float(np.interp(t+h,q279.AGES,q279.OTHER_M));on=float(np.interp(t+h,q279.AGES,q279.OTHER_N))
        def inv(c):
            x=max(0.,c)*R*T/G; d=om-x/MW
            a=2*x*on/(d+math.sqrt(d*d+4*x*on))
            da=(on+a/MW)*R*T/G/(2*a+d)
            return a,da
        q=np.divide(m,V,out=np.zeros(self.n),where=V>0);q[ai]=ca
        support=np.r_[0.,g]+np.r_[g,0.]
        diag=V+ds*support;diag[blocked]=1.
        ab=np.zeros((3,self.n));ab[0,1:]=-ds*g;ab[2,:-1]=-ds*g
        def residual(q,jac=False):
            a,da=inv(q[ai]); newM=V*q;newM[ai]=a
            inc,derivative=self.dose(b,q,ds,accessible)
            flux=ds*g*(q[:-1]-q[1:])
            res=newM-m+inc+np.r_[flux,0.]-np.r_[0.,flux]
            res[blocked]=q[blocked]
            if jac:
                ab[1]=diag+derivative;ab[1,ai]=da+ds*support[ai]
            return res,newM,inc
        for it in range(40):
            f,newM,inc=residual(q,True); norm=float(np.max(np.abs(f)))
            if norm<1e-13:break
            dq=solve_banded((1,1),ab,-f,check_finite=False)
            weight=1.
            for ls in range(40):
                trial=q+weight*dq
                if np.min(trial)>=-1e-20:
                    trial=np.maximum(trial,0)
                    nf,_,_=residual(trial)
                    if np.max(np.abs(nf))<norm:
                        q=trial; break
                weight*=.5
            else:
                if norm<2e-11:break
                raise RuntimeError(f'{C.name} stalled {t:g} {norm:g}')
        else:raise RuntimeError('Newton stalled')
        f,newM,inc=residual(q)
        newB=b+inc
        raw=float(newM.sum()+newB.sum()-m.sum()-b.sum())
        assert abs(raw)<3e-10
        newM[ai]+=M0-float(newM.sum()+newB.sum())
        assert np.all(newM>=0) and np.all(newB>=b) and np.all(newB<=self.cap+1e-13)
        return newM,newB,it+1,abs(raw),float(np.max(np.abs(f)))
    def run(self,dt=.25,end=178.):
        C=self.C; m=np.zeros(self.n);b=np.zeros(self.n);m[self.ai]=M0
        times=np.unique(np.r_[np.arange(0.,end+dt/2,dt),np.arange(math.floor(end)+1),end,
                 [q279.THAW_DAY] if C.thaw and end>q279.THAW_DAY else []])
        times=times[(times>=0)&(times<=end)]
        trace=[]; raw=0.; mass=0.; res=0.; checks=0; num=0; shellBound=0.
        def report(t):
            return dict(day=t,air=float(m[self.ai]),pore=float(m[self.pi:].sum()),film=float(m[:self.nf].sum()),
                        externalBound=float(b[0]) if self.nf else 0.,capBound=float(b[self.pi:self.pi+self.rowSub].sum()),
                        belowBound=float(b[self.pi+self.rowSub:].sum()))
        trace.append(report(0.))
        for t,t2 in zip(times[:-1],times[1:]):
            thawed=C.thaw and t>=q279.THAW_DAY
            b0=b.copy()
            m,b,n,err,nres=self.step(t,t2-t,m,b,thawed)
            num+=n;raw=max(raw,err);res=max(res,nres);mass=max(mass,abs(float(m.sum()+b.sum()-M0)))
            assert np.all(m>=0);checks+=self.n
            assert np.all(b>=b0);checks+=self.n
            assert np.all(b<=self.cap+1e-13);checks+=self.n
            assert abs(float(m.sum()+b.sum()-M0))<1e-12;checks+=1
            if not thawed:
                assert np.count_nonzero(b)==0 and np.count_nonzero(m[:self.ai])==0 and np.count_nonzero(m[self.pi:])==0;checks+=2*self.n-1
            else:
                V,_,_,_=self.geometry(t2,m[self.ai],True)
                cc=np.divide(m,V,out=np.zeros_like(V),where=V>0)
                cmax=max(cc[self.pi:self.pi+self.rowSub],default=0.)
                shellBound=max(shellBound,float(self.radialVolume.sum()*C.liquidK*cmax))
            if t2==int(t2) or t2==q279.THAW_DAY or t2==end:trace.append(report(float(t2)))
        assert b.sum()<=self.totalCap+1e-13
        if C.ks==0 or not C.thaw:assert np.count_nonzero(b)==0
        V,g,_,_=self.geometry(100.,m[self.ai],True)
        pathR=float(np.sum(1/g[self.ai:self.center[0]]))
        expectedR=C.rg/(C.area*(PHI/q279.TAU)*C.liquidD*C.liquidK)
        assert math.isclose(pathR,expectedR,rel_tol=1e-14)
        p=q279.air_props(end,m[self.ai])[2]
        out=dict(case=dataclasses.asdict(C),sub=self.sub,bulk=self.bulk,filmNodes=self.nf,n=self.n,physicalRows=self.nrow,dt=dt,
            centerDepth=[float((i+.5)*self.rowLength) for i in range(self.nrow)],grainCountRow=self.Nrow,
            exteriorGrains=self.Nexp,exteriorEquivalentGrains=self.Next,externalArea=self.outerArea,
            externalLiquidVolume=self.outerArea*C.exteriorFilm,radialShellVolume=self.radialVolume.tolist(),
            radialStorageUpper=shellBound,radialExchangeTime_s=self.radialThickness**2/C.liquidD,
            fixedPathResistance=pathR,totalCapacity=self.totalCap,capacity=self.cap.tolist(),
            finalM=m.tolist(),finalB=b.tolist(),bound=float(b.sum()),pO2EndPa=p,
            heatProxy_J_m2=float(b.sum()*q279.HEAT_FE_PROXY),trace=trace,
            checks=checks,maxRawMassResidual=raw,maxMassResidual=mass,maxNonlinearResidual=res,iterations=num)
        if math.isinf(out['case']['Dprod']):out['case']['Dprod']=None
        return out

def cases():
    from dataclasses import replace
    base=Case('buried-only')
    exposed=replace(base,name='full-eligible',exteriorContact=1.)
    groups=[]
    for C in [base,exposed,replace(exposed,name='thin-film',exteriorFilm=1e-6),
               replace(exposed,name='passivating',ks=1e-6,Dprod=1e-12)]:
        for sub,bulk,film,dt in [(1,16,1,.5),(3,32,2,.25),(5,64,4,.125)]:
            groups.append((C,sub,bulk,film,dt))
    for sub,bulk,film,dt in [(3,32,2,.125),(5,64,8,.125)]:
        groups.append((exposed,sub,bulk,film,dt))
    samples=[
        replace(exposed,name='barely-exposed',exteriorContact=.01),
        replace(exposed,name='half-exposed',exteriorContact=.5),
        replace(exposed,name='thick-film',exteriorFilm=100e-6),
        replace(exposed,name='fine-grains',rg=25e-6),
        replace(exposed,name='small-grains',rg=50e-6),
        replace(exposed,name='coarse-grains',rg=250e-6),
        replace(exposed,name='large-grains',rg=500e-6),
        replace(exposed,name='radial-zero',radialFilmFrac=0.),
        replace(exposed,name='radial-thick',radialFilmFrac=.25),
        replace(exposed,name='strong-product-barrier',Dprod=1e-18),
        replace(exposed,name='pre-shell',Dprod=1e-12,ks=1e-6,shellFrac=.1),
        replace(exposed,name='small-K',liquidK=.005),
        replace(exposed,name='small-D',liquidD=1e-10),
        replace(exposed,name='one-tenth-area',area=.1),
        replace(exposed,name='noReaction',ks=0.),
        replace(exposed,name='ice-closed',thaw=False),
        replace(base,name='inert-cap',capReactive=False)]
    groups.extend((C,3,32,2,.25) for C in samples)
    return groups

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--quick',action='store_true');ap.add_argument('--output',default=str(HERE/'results.json'));args=ap.parse_args()
    jobs=cases()
    if args.quick:jobs=jobs[:4]+jobs[-3:]
    rows=[]
    for C,sub,bulk,film,dt in jobs:
        r=Model(C,sub,bulk,film).run(dt)
        rows.append(r); pathlib.Path(args.output+'.partial').write_text(json.dumps(rows,allow_nan=False)); print(C.name,sub,bulk,film,dt,r['bound'],r['trace'][-1],flush=True)
    old=json.loads(__import__('gzip').open(HERE.parent/'Q-279/results.json.gz','rt').read())
    oldR=next(x for x in old['rows'] if x['case']['name']=='reactiveThawPlug-k0.001-prodinf')
    oldFine=next(x for x in json.loads((HERE.parent/'Q-279/refinement.json').read_text()) if x['name']==oldR['case']['name'])
    out=dict(schema='Q288 finite grain rows and explicit film v1',q279SHA=hashlib.sha256(Q279.read_bytes()).hexdigest(),
      airInitial=M0,capacityPerVolume=S,thawDay=q279.THAW_DAY,IXtarget=q279.TARGET,
      Q279ReactiveMesh={'32':oldR['coarseBound'],'64':oldR['bound'],'128':oldFine['bound128dt0125']},rows=rows)
    pathlib.Path(args.output).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
