"""Conditional Q48 detailed raster; native face kernel and adaptive paired sweeps.
No pools, no external sources; no sinks in this comparison."""
import ctypes as C, subprocess, tempfile, pathlib, hashlib, importlib.util, math,time,copy
import numpy as np
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q52q58',HERE.parent/'Q-52/model.py');q52=importlib.util.module_from_spec(spec);spec.loader.exec_module(q52);q48=q52.q48
F=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');I=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
_lib=None

def native():
    global _lib
    if _lib is None:
        src=HERE/'kernel.cpp';tag=hashlib.sha256(src.read_bytes()).hexdigest()[:16]
        with tempfile.TemporaryDirectory() as tmp:
            so=pathlib.Path(tmp)/(tag+'.so');subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',str(src),'-o',str(so)],check=True)
            _lib=C.CDLL(str(so));_lib.sweep.argtypes=[F,F,F,I,I,F,F,C.c_size_t,C.c_double,C.c_double,C.c_double,C.c_double,F];_lib.sweep.restype=None
    return _lib.sweep

class Solver:
    def __init__(self,g,v,p=q48.Friction(),mobile=True):
        # Copy and validate arrays before the C ABI: ctypes checks dtype/stride,
        # not length or indices. Do not retain externally mutable geometry.
        g=copy.copy(g);g.z=np.array(g.z,dtype=float,order='C',copy=True);g.area=np.array(g.area,dtype=float,order='C',copy=True);g.valid=np.array(g.valid,dtype=bool,copy=True)
        if g.z.ndim!=1 or g.area.shape!=g.z.shape or np.prod(g.shape)!=len(g.z) or g.valid.shape!=g.shape or not np.all(np.isfinite(g.z)&np.isfinite(g.area)&(g.area>0)):raise ValueError('grid state arrays')
        g.colors=list(g.colors)
        if len(g.colors)!=4:raise ValueError('four colors required')
        width=g.shape[1];N=len(g.z)
        for k,c in enumerate(g.colors):
            if len(c)!=4:raise ValueError('face tuple')
            a,b,d,w=(np.asarray(x) for x in c)
            if a.ndim!=1 or any(x.shape!=a.shape for x in (b,d,w)) or not np.issubdtype(a.dtype,np.integer) or not np.issubdtype(b.dtype,np.integer) or np.any(a<0) or np.any(b<0) or np.any(a>=N) or np.any(b>=N) or not np.all(np.isfinite(d)&np.isfinite(w)&(d>0)&(w>0)):raise ValueError('face geometry')
            if np.unique(np.concatenate((a,b))).size!=2*a.size or not np.all(g.valid.ravel()[a]&g.valid.ravel()[b]):raise ValueError('face color not disjoint')
            if k<2:
                if not np.all((b==a+1)&(a//width==b//width)&(a%width%2==k)):raise ValueError('non-cardinal face')
            elif not np.all((b==a+width)&(a//width%2==k-2)):raise ValueError('non-cardinal face')
        self.g=g;self.v=np.asarray(v,dtype=float).ravel().copy();self.p=p;self.mobile=bool(mobile)
        if self.v.shape!=g.area.shape or not np.all(np.isfinite(self.v)&(self.v>=0)) or np.any(self.v[~g.valid.ravel()]!=0):raise ValueError('initial finite volume')
        gg,self.pruning=q52.prune(g,self.v);self.colors=[(np.ascontiguousarray(a,dtype=np.int64),np.ascontiguousarray(b,dtype=np.int64),np.ascontiguousarray(d,dtype=float),np.ascontiguousarray(w,dtype=float)) for a,b,d,w in gg.colors]
        self.sweep=native();self.start=float(self.v.sum());self.pe0=q48.state_energy(g,self.v)
    def step(self,v,dt,parity):
        if not isinstance(v,np.ndarray) or v.shape!=self.v.shape or v.dtype!=np.float64 or not v.flags.c_contiguous or not v.flags.writeable or not np.all(np.isfinite(v)&(v>=0)) or np.any(v[~self.g.valid.ravel()]!=0) or not math.isfinite(dt) or dt<=0 or type(parity)!=int or parity<0:raise ValueError('step state/time')
        if q52.maxwet(self.g,v)>q52.maxwet(self.g,self.v)+1e-8:raise ValueError('step exceeds initial head bound')
        return self._step(v,dt,parity)
    def _step(self,v,dt,parity):
        out=np.zeros(3);p=self.p
        if self.mobile:
            for a,b,d,w in (self.colors if parity%2==0 else self.colors[::-1]):self.sweep(v,self.g.z,self.g.area,a,b,d,w,len(a),dt,p.nu,p.n,p.g,out)
        return out
    def run(self,duration=3600.,dt=.46875,*,adaptive=False,tol=.005,min_dt=.03125,mask=None,record=6):
        if not (math.isfinite(duration) and duration>=0 and math.isfinite(dt) and dt>0 and math.isfinite(min_dt) and 0<min_dt<=dt and math.isfinite(tol) and tol>0 and isinstance(record,int) and record>0):raise ValueError('time/controller')
        v=self.v.copy();t=0.;step=0;attempts=0;rejected=0;floor=0;stats=np.zeros(3);rows=[];accepted=[];max_error=0.;mask=np.asarray(mask,bool).ravel() if mask is not None else np.ones(v.shape,bool)
        if mask.shape!=v.shape:raise ValueError('mask')
        def row():return dict(time_s=t,volume_residual_m3=float(v.sum())-self.start,PE_residual_J=self.p.g*q48.RHO*(q48.state_energy(self.g,v)+stats[0]-self.pe0),outside_m3=float(v[~mask].sum()),gross_m3=stats[1],wet_cells=int(np.count_nonzero(v)))
        clock=time.perf_counter();rows.append(row());h=dt
        for target in np.linspace(0,duration,record+1)[1:]:
            while t<target-1e-12:
                h=min(h,target-t);attempts+=1
                if adaptive:
                    coarse=v.copy();self._step(coarse,h,step)
                    fine=v.copy();f=self._step(fine,h/2,step)+self._step(fine,h/2,step+1)
                    err=float(np.abs(coarse-fine).sum())/max(1e-9,float(np.abs(fine-v).sum()))
                    if err>tol and h>min_dt*(1+1e-12):rejected+=1;h=max(min_dt,h*.5);continue
                    if err>tol:floor+=1
                    max_error=max(max_error,err);v=fine;stats+=f;step+=2
                else:stats+=self._step(v,h,step);step+=1
                t+=h;accepted.append(h)
                if adaptive:h=min(dt,h*(2. if err<tol/4 else 1.))
                else:h=dt
            rows.append(row())
        return dict(final=v.reshape(self.g.shape),rows=rows,seconds=time.perf_counter()-clock,steps=step,attempts=attempts,rejected=rejected,floor_exceeded=floor,max_accepted_error=max_error,min_accepted_dt=min(accepted,default=0),max_accepted_dt=max(accepted,default=0),pruning=self.pruning,transfers=int(stats[2]))
