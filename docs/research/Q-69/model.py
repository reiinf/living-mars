"""Finite prescribed liquid donor routing on the actual Q58 face kernel.
A donor is an isolated liquid tank with finite volume and hydrostatic potential,
not rain, inferred melt, added world water, or a phase-energy closure."""
import pathlib,importlib.util,sys,math,time
from dataclasses import dataclass
import numpy as np
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q69_q58',HERE.parent/'Q-58/model.py')
q58=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q58;spec.loader.exec_module(q58)
q48=q58.q48;q52=q58.q52
@dataclass(frozen=True)
class Donor:
    cell:int
    bed_m:float # same normalized datum as q48.Grid.z
    area_m2:float
    volume_m3:float
    def __post_init__(self):
        if type(self.cell)!=int or self.cell<0 or not all(math.isfinite(x) for x in (self.bed_m,self.area_m2,self.volume_m3)) or self.area_m2<=0 or self.volume_m3<0 or max(abs(self.bed_m),self.area_m2,self.volume_m3)>1e12 or self.area_m2<1e-9:raise ValueError('finite donor geometry/stock')
@dataclass(frozen=True)
class Pulse:
    time_s:float
    donor:int
    request_m3:float
    def __post_init__(self):
        if type(self.donor)!=int or self.donor<0 or not all(math.isfinite(x) and x>=0 for x in (self.time_s,self.request_m3)) or self.request_m3>1e12:raise ValueError('finite scheduled release')

def inject(g,v,donor,old,request):
    """Gravity-enabled prescribed pulse, no negative or manufactured stock.
    Instantaneous numerical release (not a calibrated transfer time).
    Source and receiver share one gravitational datum, donor disconnected except
    during scheduled pulse. Head and finite stock cap the prescribed request."""
    if not isinstance(donor,Donor) or not isinstance(v,np.ndarray) or v.shape!=g.area.shape or v.dtype!=np.float64 or not v.flags.writeable or not np.all(np.isfinite(v)&(v>=0)) or donor.cell>=len(v) or not g.valid.ravel()[donor.cell] or not all(math.isfinite(x) and x>=0 for x in (old,request)) or old>donor.volume_m3 or request>1e12:raise ValueError('source state/stock/request')
    j=donor.cell;A=donor.area_m2;B=g.area[j]
    h=old/A;hr=v[j]/B;D=(donor.bed_m-g.z[j])+(h-hr)
    over=h-max(0.,g.z[j]-donor.bed_m)
    eq=max(0.,D/(1/A+1/B))
    cap=min(old,max(0.,over*A),eq,request)
    if not (cap>0 and D>0 and over>0):return old,dict(request_m3=request,debit_m3=0.,credit_m3=0.,D_m=D,head_after_m=D,source_diss_m4=0.,source_PE_decrease_m4=0.,receiver_PE_increase_m4=0.)
    quantum=max(float(np.spacing(old)),float(np.spacing(v[j]+cap)))
    proposal=math.floor(cap/quantum)*quantum;new=old-proposal;debit=old-new
    if debit>cap or debit<0:debit=0.
    vr=float(v[j]);newr=vr+debit;credit=newr-vr
    after=(donor.bed_m-g.z[j])+((old-debit)/A-newr/B)
    dE=(donor.bed_m+h)*debit-.5*debit*debit/A
    rE=(g.z[j]+hr)*credit+.5*credit*credit/B
    diss=dE-rE
    # Round-off credit may differ by <= a last bit; never debit beyond stock/head.
    if diss < -1e-11*max(1.,abs(dE),abs(rE)) or after < -1e-11*max(1.,abs(D),abs(h),abs(hr)):raise AssertionError('source reversed head/energy')
    if abs(debit-credit)>2*quantum:raise AssertionError('source rounding imbalance')
    v[j]=newr
    return old-debit,dict(request_m3=request,debit_m3=debit,credit_m3=credit,D_m=D,head_after_m=after,source_diss_m4=diss,source_PE_decrease_m4=dE,receiver_PE_increase_m4=rE)

class Routing:
    def __init__(self,g,initial,donors=(),p=q48.Friction(),mobile=True):
        # Actual Q58 validated grid, stock and C ABI. Native calls are private
        # and performed only on copied validated grid/state.
        self._base=q58.Solver(g,initial,p,mobile);self._g=self._base.g;self._v0=self._base.v.copy();self.p=p;self.mobile=bool(mobile)
        self.donors=tuple(donors)
        if any(not isinstance(d,Donor) or d.cell>=len(self._v0) or not self._g.valid.ravel()[d.cell] for d in self.donors):raise ValueError('donor cell')
        self._full=[tuple(np.array(x,dtype=(np.int64 if j<2 else np.float64),order='C',copy=True) for j,x in enumerate(c)) for c in self._g.colors]
        self._threshold=[np.maximum(self._g.z[c[0]],self._g.z[c[1]]) for c in self._full]
        # No public mutable face list; validate through Q58 once and freeze the
        # retained native input geometry. Only each run's local volume is writable.
        for arr in (self._g.z,self._g.area,self._g.valid,self._v0,*self._threshold,*(x for c in self._full for x in c)):arr.flags.writeable=False
        self._native=q58.native()
    def run(self,pulses=(),*,duration_s=3600.,dt_s=.46875,record=6,mask=None,mode='dynamic',onProgress=None):
        if (onProgress is not None and not callable(onProgress)) or mode not in ('dynamic','full','static-negative-control') or not (math.isfinite(duration_s) and 0<=duration_s<=1e8 and math.isfinite(dt_s) and dt_s>0 and duration_s/dt_s<=1e6 and type(record)==int and 0<record<=1000):raise ValueError('mode/time')
        pulses=tuple(pulses)
        if len(pulses)>10000 or any(not isinstance(x,Pulse) or x.donor>=len(self.donors) or x.time_s>duration_s for x in pulses):raise ValueError('pulse bounds')
        if not self.mobile and any(x.request_m3>0 for x in pulses):raise ValueError('immobile scenario has no liquid transfer')
        v=self._v0.copy();stock=np.array([d.volume_m3 for d in self.donors],float)
        m=np.ones(v.shape,bool) if mask is None else np.asarray(mask,dtype=bool).ravel().copy()
        if m.shape!=v.shape:raise ValueError('mask')
        targets=sorted(set(np.linspace(0,duration_s,record+1).tolist()+[x.time_s for x in pulses]))
        events={}
        for x in pulses:events.setdefault(x.time_s,[]).append(x)
        def donor_energy():return math.fsum(d.bed_m*s+.5*s*s/d.area_m2 for d,s in zip(self.donors,stock))
        H=q52.maxwet(self._g,v);upper=H;history=[];logged=[];rows=[];count=0;face_visits=0;step=0;t=0.;acc=np.zeros(3);srcD=0.;srcPE=0.;destPE=0.;debits=0.;credits=0.
        total0=float(v.sum())+float(stock.sum());E0=q48.state_energy(self._g,v)+donor_energy()
        full_count=sum(len(c[0]) for c in self._full)
        def build():
            if mode=='full':return self._full
            return [tuple(x[z<=upper+1e-8] for x in c) for c,z in zip(self._full,self._threshold)]
        colors=build();active=sum(len(c[0]) for c in colors);initial_active=active
        def log_faces(reason,old):
            history.append(dict(time_s=t,reason=reason,actual_head_m=H if math.isfinite(H) else None,bound_m=upper if math.isfinite(upper) else None,retained_faces=active,new_faces=active-old))
        log_faces('initial',0)
        def release():
            nonlocal H,upper,colors,active,srcD,srcPE,destPE,debits,credits,count
            for event in events.get(t,()):
                d=self.donors[event.donor];stock[event.donor],r=inject(self._g,v,d,float(stock[event.donor]),event.request_m3)
                H=q52.maxwet(self._g,v)
                old=active;rebuild=False
                # Do not use the isolated donor's head. Its water becomes reachable
                # only after actual accepted release. Historical upper bound safe.
                if mode=='dynamic' and H>upper:
                    upper=H;colors=build();active=sum(len(c[0]) for c in colors);rebuild=True
                elif mode=='full' and H>upper:upper=H
                if rebuild:count+=1
                log_faces('pulse_rebuild' if rebuild else 'pulse_no_rebuild',old)
                srcD+=r['source_diss_m4'];srcPE+=r['source_PE_decrease_m4'];destPE+=r['receiver_PE_increase_m4'];debits+=r['debit_m3'];credits+=r['credit_m3']
                logged.append(dict(time_s=t,donor=event.donor,cell=d.cell,remaining_stock_m3=float(stock[event.donor]),**r))
        def row():
            Hnow=q52.maxwet(self._g,v)
            # Audit the certificate independently of pruning selection.
            if mode!='static-negative-control' and Hnow>upper+1e-8:raise AssertionError('closed interval violated head certificate')
            if not np.all(np.isfinite(v)&(v>=0)) or not np.all(stock>=0):raise AssertionError('finite stocks')
            x=dict(time_s=t,liquid_m3=float(v.sum()),donor_stock_m3=float(stock.sum()),global_stock_residual_m3=float(v.sum())+float(stock.sum())-total0,outside_m3=float(v[~m].sum()),max_head_m=Hnow if math.isfinite(Hnow) else None,positive_cells=int(np.count_nonzero(v)),gross_transport_m3=float(acc[1]),source_debit_m3=debits,source_credit_m3=credits,source_PE_decrease_J=self.p.g*q48.RHO*srcPE,receiver_PE_increase_J=self.p.g*q48.RHO*destPE,source_diss_J=self.p.g*q48.RHO*srcD,face_diss_J=self.p.g*q48.RHO*acc[0],PE_residual_J=self.p.g*q48.RHO*(q48.state_energy(self._g,v)+donor_energy()+srcD+acc[0]-E0),retained_faces=active)
            rows.append(x)
            if onProgress is not None:onProgress(x.copy())
        clock=time.perf_counter()
        release();row()
        for target in targets:
            if target==0:continue
            while t<target:
                h=min(dt_s,target-t)
                if self.mobile:
                    for a,b,d,w in (colors if step%2==0 else colors[::-1]):self._native(v,self._g.z,self._g.area,a,b,d,w,len(a),h,self.p.nu,self.p.n,self.p.g,acc)
                    face_visits+=active
                nt=target if h==target-t else t+h
                if nt<=t or step>=1000000+len(targets):raise ValueError('time stagnation/step cap')
                t=nt;step+=1
            release();row()
        return dict(final=v.reshape(self._g.shape),donor_final=stock.tolist(),rows=rows,events=logged,face_history=history,mode=mode,seconds=time.perf_counter()-clock,steps=step,full_faces=full_count,initial_retained_faces=initial_active,rebuild_count=count,face_visits=face_visits,transfers=int(acc[2]),max_abs_global_stock_residual_m3=max(abs(r['global_stock_residual_m3']) for r in rows),max_abs_PE_residual_J=max(abs(r['PE_residual_J']) for r in rows))
