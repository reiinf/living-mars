"""Independent actual Q49 low-order mixed-family spherical common-flux QA."""
import numpy as np,json,hashlib,time
from dataclasses import replace
from oracle import *
f=ROOT/'Q-49'/'sphere'/'core.py';fa=f.with_name('thermo.py')
source=hashlib.sha256(f.read_bytes()).hexdigest();adapter=hashlib.sha256(fa.read_bytes()).hexdigest()
sp=module('q49_actual_phase_qa',f);p=sp.Parameters(Tmin=155.,Tmax=310.)
def build(m,name,p):
    x=m.xyz[:,0];y=m.xyz[:,1]
    if name=='dry':
        s=170*(1+.01*x);T=228.+.15*y;w=np.zeros(m.n)
    elif name.startswith('sharp') or name=='empty_front':
        s=2000*(1+.005*x);T=np.where(x<0,265.,285.)+.1*y;w=s*.12
        if name=='empty_front':w[y<0]=0
    elif name=='triple':
        s=2200*(1+.003*x);T=np.zeros(m.n)+th.TM;w=s*.14
    elif name=='heat_cross':
        s=np.full(m.n,2000.);T=np.full(m.n,th.TM-.02);
        e=th.psat(T,'ice');a=(p.R/p.Rv)*e/(p.g*s-e);w=(a*s+.2)/(1+a)
    elif name=='global_zero_vapour':
        s=170*(1+.003*x);T=190+.1*y;w=s*.0002
    else:
        s=1600*(1+.02*x);T=272.+12.*y;w=s*(.10+.01*x)
    v=np.empty_like(s);l=np.zeros_like(s)
    for k,mk in [('ice',T<=th.TM),('liquid',T>th.TM)]:
        v[mk]=th.sat_v(T[mk],s[mk],w[mk],p,k)
        if k=='liquid':l[mk]=w[mk]-v[mk]
    if name=='triple':l=(w-v)*(.5+.4*x)
    if name=='global_zero_vapour':v*=0
    u=12*np.cross([0.,0.,1.],m.xyz)
    if name=='heat_cross':u*=0
    q=sp.state(s,T,w,v,l,m,p,u);return q
def col(q,m,p):
    s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=(w-v)-l;d=s-w
    J=m.radius*np.sum(np.cross(np.array([0.,0.,1.]),m.xyz)*q[:,1:4],axis=1)+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]
    return np.column_stack((s,q[:,4],w,v,J,d,i,l))
def direct_projection(q,p):
    s,w,H,u=conserved(q);T,v,i,l=equilibrium(s,w,H,p);return T,v,i,l
def raw_defined(q,p):
    """For raw transport book, independent admissible stable caloric T mask.
    No metastable extension. Both condensates permitted only exactly Tm.
    """
    s,w,H,u=conserved(q);v=np.asarray(q[:,6],LD);l=np.asarray(q[:,7],LD);i=(np.asarray(q[:,5],LD)-v)-l
    # Match exact float residual representation and only ignore arithmetic
    # residue when it is below declared tolerance; report separately.
    ri=(q[:,5]-q[:,6])-q[:,7];i=np.asarray(ri,LD)
    tol=LD(16)*np.finfo(float).eps*np.maximum(w,v+l)
    valid=(i>=-tol);i=np.where(abs(i)<=tol,0.,i)
    d=s-w;T=np.empty_like(H);T[:]=np.nan;im=i>0;lm=l>0
    gas=valid&~im&~lm
    T[gas]=(H[gas]-v[gas]*(p.vapour_offset+p.href))/(p.cp*d[gas]+p.cpv*v[gas])
    mixed=valid&im&lm
    if np.any(mixed):
        hh=hmix(np.full(mixed.sum(),th.TM,LD),s[mixed],w[mixed],v[mixed],i[mixed],l[mixed],p)
        good=abs(hh-H[mixed])<=LD(64)*np.finfo(float).eps*np.maximum(1,abs(H[mixed]));T[np.flatnonzero(mixed)[good]]=th.TM
    for kind,mk,aa,bb in [('ice',valid&im&~lm,p.Tmin,th.TM),('liquid',valid&lm&~im,th.TM,p.Tmax)]:
        if not mk.any():continue
        ss,ww,vv,ii,ll,HH=(x[mk] for x in (s,w,v,i,l,H));lo=np.full(len(ss),aa,LD);hi=np.full(len(ss),bb,LD)
        fn=lambda t:hmix(t,ss,ww,vv,ii,ll,p)
        ok=(HH>=fn(lo)-64*np.finfo(float).eps*np.maximum(1,abs(HH)))&(HH<=fn(hi)+64*np.finfo(float).eps*np.maximum(1,abs(HH)))
        for _ in range(60):
            mid=(lo+hi)/2;great=fn(mid)>HH;lo=np.where(great,lo,mid);hi=np.where(great,mid,hi)
        TT=(lo+hi)/2;T[np.flatnonzero(mk)[ok]]=TT[ok]
    valid=np.isfinite(T)&(T>=p.Tmin-1e-10)&(T<=p.Tmax+1e-10)
    return valid,T,s,w,v,i,l
def audit(q,m,p,seconds,heat=None):
    stats=dict(steps=0,max_stage_error=0.,max_raw_component_metric=0.,max_J_absolute_Nms_m2=0.,max_phase_conserved_error=0.,max_phase_v_l_error=0.,max_phase_oracle_T_K=0.,max_phase_oracle_kg_m2=0.,
      max_phase_oracle_relative=0.,max_oracle_energy_relative=0.,min_pressure_entropy_valid_raw=float('inf'),min_area_entropy_valid_raw=float('inf'),
      raw_invalid_entropy_samples=0,raw_valid_entropy_samples=0,raw_negative_dependent_ice_min=0.,max_raw_negative_ice_ratio=0.,min_independent_species=1e99,negative_independent_species_count=0,
      max_phase_saturation=0.,max_gross_outgoing=0.,max_J_error=0.,triple_samples=0,sampled_steps=0)
    A=np.asarray(m.area,LD);initial=q.copy();init_proj=sp.phase(q,p)
    def comparison(q):
        TT,V,I,L=direct_projection(q,p);T=sp.quantities(q,p)[2];cc=col(q,m,p)
        observed=np.column_stack((q[:,6],cc[:,6],q[:,7]));expected=np.column_stack((V,I,L))
        err=abs(observed-expected)
        stats['max_phase_oracle_T_K']=max(stats['max_phase_oracle_T_K'],float(np.max(abs(TT-T))))
        stats['max_phase_oracle_kg_m2']=max(stats['max_phase_oracle_kg_m2'],float(np.max(err)))
        stats['max_phase_oracle_relative']=max(stats['max_phase_oracle_relative'],float(np.max(err/np.maximum(1,q[:,5,None]))))
        s,w,H,u=conserved(q);HH=hmix(TT,s,w,V,I,L,p)
        stats['max_oracle_energy_relative']=max(stats['max_oracle_energy_relative'],float(np.max(abs(HH-H)/np.maximum(1,abs(H)))))
        pv=p.g*s*p.Rv*V/(p.R*(s-w)+p.Rv*V);es=np.empty_like(TT)
        for k,mk in [('ice',TT<=th.TM),('liquid',TT>th.TM)]:
            if mk.any():es[mk]=th.psat(TT[mk],k)
        defect=np.where(I+L>1e-11,abs(pv/es-1),np.maximum(0,pv/es-1))
        stats['max_phase_saturation']=max(stats['max_phase_saturation'],float(np.max(defect)))
        return TT,V,I,L
    comparison(init_proj)
    def callback(**r):
        stats['steps']+=1
        old,raw,new,F,dt=(r[k] for k in ('old','raw','final','flux','dt'))
        a,b=col(old,m,p),col(raw,m,p);scat=np.zeros_like(a)
        np.add.at(scat,m.l,-F);np.add.at(scat,m.r,F);scat*=dt/m.area[:,None]
        scat[:,1]+=dt*np.asarray(r['heat']);scat[:,4]+=dt*np.asarray(r.get('j_source',np.zeros(m.n)))
        scales=np.maximum(1,np.maximum(abs(a),abs(b)))
        err=abs(b-a-scat);e=np.max(err/scales,axis=0)
        stats['max_raw_component_metric']=max(stats['max_raw_component_metric'],float(e.max()))
        # Axial J can be physically almost zero on nonrotating heat control.
        # Report absolute residual separately; characteristic includes mass*R*c.
        ss,uu,TT,PI,*_=sp.quantities(old,p)
        Jscale=max(1.,np.max(abs(a[:,4])),np.max(abs(b[:,4])),m.radius*np.max(ss)*np.max(np.sqrt(PI/ss)))
        e[4]=np.max(err[:,4])/Jscale
        stats['max_J_absolute_Nms_m2']=max(stats['max_J_absolute_Nms_m2'],float(np.max(err[:,4])))
        stats['max_stage_error']=max(stats['max_stage_error'],float(e.max()));stats['max_J_error']=max(stats['max_J_error'],float(e[4]))
        stats['max_phase_conserved_error']=max(stats['max_phase_conserved_error'],float(np.max(abs(new[:,:6]-raw[:,:6]))))
        stats['max_phase_v_l_error']=max(stats['max_phase_v_l_error'],float(np.max(abs(new[:,6:]-raw[:,6:]-r['phase_delta']))))
        expected=a[:,[5,3,6,7]]+scat[:,[5,3,6,7]]
        stats['min_independent_species']=min(stats['min_independent_species'],float(expected.min()));stats['negative_independent_species_count']+=int((expected<0).sum())
        stats['raw_negative_dependent_ice_min']=min(stats['raw_negative_dependent_ice_min'],float(b[:,6].min()))
        stats['max_raw_negative_ice_ratio']=max(stats['max_raw_negative_ice_ratio'],float(np.max(np.maximum(0,-b[:,6])/np.maximum(1,raw[:,5]))))
        fl=F[:,[0,5,3,6,7]];stocks=a[:,[0,5,3,6,7]];out=np.zeros_like(stocks)
        np.add.at(out,m.l,np.maximum(fl,0));np.add.at(out,m.r,np.maximum(-fl,0));out*=dt/m.area[:,None]
        frac=np.divide(out,stocks,out=np.zeros_like(out),where=stocks>0)
        stats['max_gross_outgoing']=max(stats['max_gross_outgoing'],float(frac.max()))
        if stats['steps']<=3 or stats['steps']%50==0 or seconds<1000:
            TT,V,I,L=comparison(new);valid,T,S,W,v,i,l=raw_defined(raw,p)
            stats['raw_valid_entropy_samples']+=int(valid.sum());stats['raw_invalid_entropy_samples']+=int((~valid).sum())
            if valid.any():
                z=valid
                try:
                    e0=pressure_entropy(T[z],S[z],W[z],v[z],i[z],l[z],p);e1=pressure_entropy(TT[z],S[z],W[z],V[z],I[z],L[z],p)
                    aa0=area_entropy(T[z],S[z],W[z],v[z],i[z],l[z],p);aa1=area_entropy(TT[z],S[z],W[z],V[z],I[z],L[z],p)
                    stats['min_pressure_entropy_valid_raw']=min(stats['min_pressure_entropy_valid_raw'],float(np.min((e1-e0)/S[z])));stats['min_area_entropy_valid_raw']=min(stats['min_area_entropy_valid_raw'],float(np.min((aa1-aa0)/S[z])))
                except ValueError as er:raise RuntimeError('independent valid-raw entropy aborted '+str(er)) from er
            stats['triple_samples']+=int(np.sum((I>1e-11)&(L>1e-11)));stats['sampled_steps']+=1
    r,info=sp.run(q,m,p,seconds,dtmax=100. if seconds<=1000 else np.inf,heat=heat,on_flux=callback)
    comparison(r)
    for key in ('min_pressure_entropy_valid_raw','min_area_entropy_valid_raw'):
        if not np.isfinite(stats[key]):stats[key]=None
    return r,info,stats
rows=[]
for lev,name,sec in [(1,'dry',600.),(1,'sharp',600.),(2,'sharp',3600.),(2,'sharp',88775.),(1,'empty_front',3600.),(2,'empty_front',600.),(1,'triple',3600.),(2,'triple',600.),(1,'global_zero_vapour',600.),(1,'heat_cross',2000.)]:
    m=sp.Mesh(lev);pp=replace(p,rotation=0.) if name=='heat_cross' else p;q=build(m,name,pp);heat=(lambda t:np.full(m.n,200.)) if name=='heat_cross' else None
    t=time.perf_counter();rec=dict(case=name,n=m.n,seconds=sec)
    try:
        r,info,stats=audit(q,m,pp,sec,heat);rec.update(status='pass',ledger=info,independent=stats)
    except (ValueError,RuntimeError) as e:rec.update(status='fail closed',reason=str(e))
    rec['seconds_cpu']=time.perf_counter()-t;rows.append(rec);print(json.dumps(rec),flush=True)
assert source==hashlib.sha256(f.read_bytes()).hexdigest() and adapter==hashlib.sha256(fa.read_bytes()).hexdigest()
print(json.dumps(dict(kind='source_identity',core_sha=source,thermo_sha=adapter)),flush=True)
