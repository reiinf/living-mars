"""Actual Q54 shared-correction high-order sphere QA against Q49."""
import numpy as np,json,hashlib,time
from dataclasses import replace
from limiter import *
from pathlib import Path
f=ROOT/'Q-54'/'sphere'/'core.py';source=hashlib.sha256(f.read_bytes()).hexdigest()
sp=module('q54_actual_qa',f);ora=module('q54_independent_q49_oracle',ROOT/'Q-49'/'phase-qa'/'oracle.py')
p=sp.Parameters(Tmin=155.,Tmax=310.)
LD=np.longdouble;hmix=ora.hmix;conserved=ora.conserved
def build(m,name,p):
 x=m.xyz[:,0];y=m.xyz[:,1]
 if name.startswith('dry'):s=170*(1+.01*x);T=228+.15*y;w=np.zeros(m.n)
 elif name=='cold_zero_vapour':s=170*(1+.003*x);T=188+.1*y;w=s*.0002
 elif name.startswith('warm'):s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x)
 elif name=='triple':s=2200*(1+.003*x);T=np.full(m.n,th.TM);w=s*.14
 elif name=='heat_cross':
    s=np.full(m.n,2000.);T=np.full(m.n,th.TM-.02);e=th.psat(T,'ice');a=(p.R/p.Rv)*e/(p.g*s-e);w=(a*s+.2)/(1+a)
 else:s=2000*(1+.005*x);T=np.where(x<0,265.,285.)+.1*y;w=s*.12
 if name=='empty_water':w[y<0]=0
 if name=='warm_tiny_water':w[y<0]=1e-20
 v=np.empty_like(s);l=np.zeros_like(s)
 for k,mk in [('ice',T<=th.TM),('liquid',T>th.TM)]:
    v[mk]=th.sat_v(T[mk],s[mk],w[mk],p,k)
    if k=='liquid':l[mk]=w[mk]-v[mk]
 if name=='cold_zero_vapour':v*=0
 if name=='warm_mixed_zero_liquid':v[x>0]=w[x>0];l=w-v
 if name=='triple':l=(w-v)*(.5+.4*x)
 u=12*np.cross([0.,0.,1.],m.xyz)
 if name=='heat_cross':u*=0
 return sp.state(s,T,w,v,l,m,p,u)
def cols(q,m,p):
 s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=(w-v)-l;d=s-w
 J=m.radius*np.sum(np.cross(np.array([0.,0.,1.]),m.xyz)*q[:,1:4],axis=1)+p.rotation*m.radius**2*(1-m.xyz[:,2]**2)*q[:,0]
 return np.column_stack((s,q[:,4]-p.href*w,w,v,J,d,i,l))
def flux0(F,p):
 z=F.copy();z[:,1]-=p.href*z[:,2];return z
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

def audit(q,m,p,sec,high=True,active=True,heat=None):
 st=dict(stages=0,max_blend_error=0.,max_common_scatter=0.,max_J_characteristic=0.,max_J_abs=0.,max_phase_conserved_error=0.,max_phase_delta_error=0.,max_low_phase_conserved_error=0.,max_low_common_scatter=0.,max_low_phase_oracle_relative=0.,min_independent_species=1e99,negative_independent_species_count=0,raw_residual_ice_min=0.,gross_outgoing_max=0.,zero_donor_outgoing_count=0.,max_phase_oracle_T=0.,max_phase_oracle_relative=0.,sampled_steps=0,min_frozen_SA_delta=None,min_phase_SP_valid_raw=None)
 A=np.asarray(m.area,np.longdouble);M=np.sum(A*np.asarray(q[:,0],np.longdouble))
 def oracle(q):
    T,v,i,l=ora.phase_from_q(q,p);pa=cols(q,m,p)
    if not active:return
    exp=np.column_stack((v,i,l));actual=np.column_stack((pa[:,3],pa[:,6],pa[:,7]));TT=sp.quantities(q,p)[2]
    st['max_phase_oracle_T']=max(st['max_phase_oracle_T'],float(np.max(abs(TT-T))))
    st['max_phase_oracle_relative']=max(st['max_phase_oracle_relative'],float(np.max(abs(actual-exp)/np.maximum(1,q[:,5,None]))))
 def callback(**r):
    st['stages']+=1
    old,raw,new,dt=r['old'],r['raw'],r['final'],r['dt'];F=flux0(r['flux'],p);F0=flux0(r['low_flux'],p);FH=flux0(r['high_flux'],p);theta=r['alpha']
    assert np.min(theta)>=0 and np.max(theta)<=1
    ff=F0+theta[:,None]*(FH-F0)
    st['max_blend_error']=max(st['max_blend_error'],float(np.max(abs(ff-F)/np.maximum(1,np.maximum(abs(F),abs(ff))))))
    a,b=cols(old,m,p),cols(raw,m,p);S=dt*scatter(m.l,m.r,F,m.n)/m.area[:,None]
    S[:,1]+=dt*np.asarray(r['heat']);S[:,4]+=dt*np.asarray(r['j_source'])
    err=abs(b-a-S);scale=np.maximum(1,np.maximum(abs(a),abs(b)));rel=np.max(err/scale,axis=0)
    ss,uu,TT,PI,*_=sp.quantities(old,p);jc=max(1.,np.max(abs(a[:,4])),np.max(abs(b[:,4])),m.radius*np.max(ss)*np.max(np.sqrt(PI/ss)))
    rel[4]=np.max(err[:,4])/jc;st['max_J_characteristic']=max(st['max_J_characteristic'],float(rel[4]));st['max_J_abs']=max(st['max_J_abs'],float(np.max(err[:,4])));st['max_common_scatter']=max(st['max_common_scatter'],float(rel.max()))
    st['max_phase_conserved_error']=max(st['max_phase_conserved_error'],float(np.max(abs(new[:,:6]-raw[:,:6]))))
    st['max_phase_delta_error']=max(st['max_phase_delta_error'],float(np.max(abs(new[:,6:]-raw[:,6:]-r['phase_delta']))))
    # Final source exposes explicitly projected low anchor.
    if 'low_raw' in r:
        lr,lf=r['low_raw'],r['low_final'];b0=cols(lr,m,p)
        L=dt*scatter(m.l,m.r,F0,m.n)/m.area[:,None]
        L[:,1]+=dt*np.asarray(r['heat']);L[:,4]+=dt*np.asarray(r['j_source'])
        ee=np.max(abs(b0-a-L)/np.maximum(1,np.maximum(abs(a),abs(b0))),axis=0);ee[4]=np.max(abs(b0[:,4]-a[:,4]-L[:,4]))/jc
        st['max_low_common_scatter']=max(st['max_low_common_scatter'],float(ee.max()))
        st['max_low_phase_conserved_error']=max(st['max_low_phase_conserved_error'],float(np.max(abs(lf[:,:6]-lr[:,:6]))))
        if active and (st['stages']<=3 or st['stages']%50==0 or sec<1000):
            T0,V0,I0,L0=ora.phase_from_q(lr,p);cf=cols(lf,m,p)
            er=np.max(abs(np.column_stack((cf[:,3],cf[:,6],cf[:,7]))-np.column_stack((V0,I0,L0)))/np.maximum(1,lr[:,5,None]))
            st['max_low_phase_oracle_relative']=max(st['max_low_phase_oracle_relative'],float(er))
    expected=a[:,[5,3,6,7]]+S[:,[5,3,6,7]]
    st['min_independent_species']=min(st['min_independent_species'],float(expected.min()));st['negative_independent_species_count']+=int((expected<0).sum());st['raw_residual_ice_min']=min(st['raw_residual_ice_min'],float(b[:,6].min()))
    stocks=a[:,[0,5,3,6,7]];out=dt*outgoing(m.l,m.r,F[:,[0,5,3,6,7]],m.n)/m.area[:,None]
    st['zero_donor_outgoing_count']+=int(np.sum((stocks==0)&(out>0)));r0=np.divide(out,stocks,out=np.zeros_like(out),where=stocks>0);st['gross_outgoing_max']=max(st['gross_outgoing_max'],float(r0.max()))
    if st['stages']<=3 or st['stages']%50==0 or sec<1000:
        oracle(new)
        if not active:
            delta=float(np.sum(A*(np.asarray(sp.entropy_area(new,p),np.longdouble)-np.asarray(sp.entropy_area(old,p),np.longdouble)))/M)
            st['min_frozen_SA_delta']=delta if st['min_frozen_SA_delta'] is None else min(st['min_frozen_SA_delta'],delta)
        else:
            # Independent vector stable thermal validity, no metastable
            # temperature on raw mixed cells. No per-cell production calls.
            valid,T,S,W,v,i,l=raw_defined(raw,p)
            st['valid_raw_phase_samples']=st.get('valid_raw_phase_samples',0)+int(valid.sum())
            st['invalid_raw_phase_samples']=st.get('invalid_raw_phase_samples',0)+int((~valid).sum())
            if np.any(valid):
                TT,V,I,L=ora.phase_from_q(new,p);z=valid
                e0=ora.pressure_entropy(T[z],S[z],W[z],v[z],i[z],l[z],p);e1=ora.pressure_entropy(TT[z],S[z],W[z],V[z],I[z],L[z],p)
                gain=float(np.min((e1-e0)/S[z]))
                st['min_phase_SP_valid_raw']=gain if st['min_phase_SP_valid_raw'] is None else min(st['min_phase_SP_valid_raw'],gain)
        st['sampled_steps']+=1
 r,info=sp.run(q,m,p,sec,high=high,active=active,dtmax=100. if sec<=1000 else np.inf,heat=heat,on_flux=callback)
 oracle(r);return r,info,st
rows=[]
for lev,name,sec,active in [(1,'dry',600.,False),(1,'empty_water',600.,True),(2,'empty_water',600.,True),(1,'cold_zero_vapour',600.,True),(1,'warm_mixed_zero_liquid',600.,False),(2,'warm_mixed_zero_liquid',600.,False),(2,'warm_tiny_water',600.,True),(1,'sharp_cross_triple',3600.,True),(2,'sharp_cross_triple',3600.,True),(1,'triple',3600.,True),(1,'heat_cross',2000.,True)]:
 m=sp.Mesh(lev);pp=replace(p,rotation=0.) if name=='heat_cross' else p;q=build(m,name,pp);heat=lambda t:np.full(m.n,200.) if name=='heat_cross' else None
 before=time.perf_counter();z=dict(case=name,cells=m.n,seconds=sec,active=active)
 try:
    r,ll,ii=audit(q,m,pp,sec,True,active,(heat if name=='heat_cross' else None));z.update(status='pass',ledger=ll,independent=ii)
    if sec<=600 and ((name=='empty_water' and lev==2) or name in ('warm_mixed_zero_liquid','warm_tiny_water')):
        gauge=[]
        for href in (2312345.67,-2312345.67,1e8,-1e8):
            pg=replace(pp,href=href);qg=q.copy();qg[:,4]+=href*qg[:,5]
            rg,lg=sp.run(qg,m,pg,sec,high=True,active=active,dtmax=100.)
            T=sp.quantities(r,pp)[2];Tg=sp.quantities(rg,pg)[2];u=r[:,1:4]/r[:,0,None];ug=rg[:,1:4]/rg[:,0,None]
            r0=rg.copy();r0[:,4]-=href*r0[:,5];D=abs(r-r0)
            gauge.append(dict(href=href,steps=[ll['steps'],lg['steps']],max_component_relative=float(np.max(D/np.maximum(1,abs(r)))),max_T_K=float(np.max(abs(T-Tg))),max_wind_m_s=float(np.max(np.linalg.norm(u-ug,axis=1))),max_water_kg_m2=float(D[:,5].max()),max_vapour_kg_m2=float(D[:,6].max()),max_liquid_kg_m2=float(D[:,7].max()),max_density_kg_m2=float(D[:,0].max()),max_energy_J_m2=float(D[:,4].max())))
        z['gauge']=gauge
 except (ValueError,RuntimeError) as e:z.update(status='fail closed',reason=str(e))
 z['cpu']=time.perf_counter()-before;rows.append(z);print(json.dumps(z),flush=True)
assert source==hashlib.sha256(f.read_bytes()).hexdigest()
print(json.dumps(dict(kind='source_identity',core_sha=source)),flush=True)
