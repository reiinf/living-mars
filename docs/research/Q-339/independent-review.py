#!/usr/bin/env python3
"""Independent Q339 random-overlap benchmark: cumulative path-average factorization.

Does not import the candidate solver. Input: original three published CDFs, two
k tables and CO2 CIA. Reuses only hash-pinned independent Q337 HDF/Planck/CIA
routines, not Q339 preparation, candidate script or projections. Optional compare
against saved independent-results.json for reproducibility.
"""
from pathlib import Path
import argparse, hashlib, importlib.util, json
from itertools import product
import numpy as np
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator

PIN={
    'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f',
    'modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a',
    '500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d',
    'H2O-H2O-CIA.h5':'40bbc31bf1b85734fe691fc3a343f55a560e6195268efc5c99e5ae5a21383e76',
    'H2O-N2-CIA.h5':'9e30d6dba802c1467b3ca6ad6c3823f73136de6d2493341cf84a9953c27db755',
    'H2O-k.h5':'58d3a255175ddff572ed8f1c68c856769197cc10ff374072a7f29198e9015075',
    'independent-review.py':'91f1cf24e7d514772b05663d9723fa30a3d44b05bd6d212c4aeed3927bd1fd50',
}
SPECIES_M=np.array([.0440095,.0280134,.01801528]) # kg/mol: CO2,N2,H2O
G,NA,KB=3.72,6.02214076e23,1.380649e-23
CO2=.953

def digest(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def earlier(q337):
    f=q337/'independent-review.py';assert digest(f)==PIN[f.name]
    spec=importlib.util.spec_from_file_location('reference_math_337',f)
    q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q);return q

def data(source,case):
    p=source/'profile.nc'; f=source/('modern-dry-moist.nc' if case=='6hPa' else '500hPa-dry-moist.nc')
    for s in (p,f): assert digest(s)==PIN[s.name]
    with netcdf_file(p,'r',mmap=False) as n:
        def array(kind,unit):
            v=n.variables[kind+'.'+case]
            assert v.units.decode()==unit
            if kind=='h2o':assert v.long_name.decode()=='H2O volume mixing ratio'
            return v.data.astype('float64')
        P,T,H=array('Press','Pa'),array('temp','K'),array('h2o','1')
    assert all(len(z)==len(P) for z in (T,H))
    assert np.all(np.diff(P)<0) and np.all(np.diff(T)<=0) and T[0]==250.
    assert np.all((H>=0)&(H<1-CO2))
    with netcdf_file(f,'r',mmap=False) as n:
        assert np.array_equal(n.variables['Press'][:],P)
        ref={}
        for tag in ['dry','moist']:
            values=[]
            for name in ('RadUwFluxLW','RadDwFluxLW'):
                v=n.variables[tag+'_'+name];assert v.units.decode()=='W m-2'
                values.append(v.data.copy())
            u,d=values;assert d[-1]==0.
            ref[tag]=dict(OLR=float(u[-1]),ground_down=float(d[0]),ground_up=float(u[0]))
    return P,T,H,ref

def native(P,T,H):
    i=np.where((T[:-1]>200)&(T[1:]<200))[0]
    assert len(i)==1;i=int(i[0])
    # Original source edge pressures & exact crossing of affine T(logP).
    cross=P[i]*(P[i+1]/P[i])**((200.-T[i])/(T[i+1]-T[i]))
    orig=np.sort(np.append(P,cross))[::-1]
    edges=np.sort(np.r_[orig,np.sqrt(orig[:-1]*orig[1:])])[::-1]
    p=np.sqrt(edges[:-1]*edges[1:]);dp=-np.diff(edges)
    t=np.interp(np.log(p),np.log(P[::-1]),T[::-1])
    h=np.interp(np.log(p),np.log(P[::-1]),H[::-1])
    assert np.all(dp>0) and np.all(np.isin(P,edges))
    assert abs(sum(dp)-(P[0]-P[-1]))<1e-10
    return edges,p,dp,t,h

def absorption(q,carbon,water,ci,pc,t,dp,h):
    # Per source: CO2 is fixed at 95.3% of all molecules, H2O is supplied
    # whole-air VMR, inert N2 the remainder (not 95.3% of dry fraction).
    x=np.column_stack((pc*0.+CO2,1.-CO2-h,h))
    mbar=x@SPECIES_M
    col=dp[:,None]/(mbar*G)[:,None]*x*NA*1e-4 # cm^-2
    assert np.all(x>=0) and max(abs(x.sum(axis=1)-1))<2e-16
    assert np.allclose((col@SPECIES_M)*1e4/NA,dp/G,rtol=6e-16)
    n=pc/(KB*t*1e6)
    e,co,cia,b=q.optics(carbon,ci,pc,t,col[:,0],n*x[:,0])
    # Independent interpolation implementation for water via scipy's regular-grid
    # linear interpolator (log k tabulated in increasing T,log p). Only actual
    # out-of-range modern upper-air pressure is clamped, counted in report.
    assert np.array_equal(carbon['wavelengths'],water['wavelengths'])
    assert np.array_equal(carbon['T'],water['T']) and np.array_equal(carbon['log10P'],water['log10P'])
    assert t.min()>=water['T'][0] and t.max()<=water['T'][-1]
    logp=np.log10(pc/1e5)
    pts=np.column_stack((t,np.clip(logp,water['log10P'][0],water['log10P'][-1])))
    rs=RegularGridInterpolator((water['T'],water['log10P']),water['log10k'].transpose(1,2,0,3))
    wa=(10.**rs(pts))[:,b,:]*col[:,2,None,None]
    assert np.all(wa>=0) and np.all(np.isfinite(wa))
    assert np.array_equal(carbon['weights'],water['weights'])
    assert np.all(np.diff(water['log10k'],axis=-1)>=0)
    w=water['weights']/sum(water['weights'])
    return e,co,wa,cia,w,col

def continuum_pair(tables,e,pc,t,h,col):
    # Diagnostic only, using the same fixed spectral centers. Lawful tagged
    # pair tables already contain reference-density conversion. No all-foreign
    # bath, no double count, no alternate MT_CKD.h5 and no CO2 surrogate.
    centers=np.sqrt(e[:-1]*e[1:]); ntot=pc/(KB*t*1e6)
    Hcol=col[:,2] # molecular column, per cm²
    tau={}
    for (name,tab),x in zip(tables.items(),(h,1.-CO2-h),strict=True):
        ax,tt=tab['wavelengths'],tab['T']
        assert np.all(np.diff(ax)>0) and np.all(np.diff(tt)>0) and tab['log10xs'].shape==(2000,20)
        assert np.min(t)>=tt[0] and np.max(t)<=tt[-1] and ax[0]==.5 and ax[-1]==1000.
        mask=(centers>=ax[0])&(centers<=ax[-1]); logx=np.log(centers[mask]); nt,nb=len(t),sum(mask)
        # Interpolate with an independent implementation; select domain rather
        # than extending endpoint coefficients across unsupported wavelengths.
        f=RegularGridInterpolator((tt,np.log(ax)),tab['log10xs'].T)
        pts=np.column_stack((np.repeat(t,nb),np.tile(logx,nt)))
        sigma=np.zeros((nt,len(centers)));sigma[:,mask]=10.**f(pts).reshape(nt,nb)
        tau[name]=sigma*(Hcol*x*ntot)[:,None]
        assert np.all(tau[name]>=0) and np.all(tau[name][:,~mask]==0) and np.all(np.isfinite(tau[name]))
    return tau,mask

def pathmean(C,W,Z,w,mu,paired):
    # For two independently sampled but vertically coherent k ranks, the mean
    # transmission along an entire path is the product of two 8-point means.
    # This is NOT a per-layer re-randomization nor an average of k.
    if paired=='random':
        ranks=np.sum(np.exp(-C/mu)*w,axis=-1)*np.sum(np.exp(-W/mu)*w,axis=-1)
    elif paired=='comonotonic':
        ranks=np.sum(np.exp(-(C+W)/mu)*w,axis=-1)
    else: raise ValueError(paired)
    return ranks*np.exp(-Z/mu)

def independent_flux(C,W,Z,F,S,w,paired):
    mu,weight=np.polynomial.legendre.leggauss(4);mu=(mu+1)/2; weight=mu*weight
    ans=[]
    for rev in (True,False): # distance from the viewed boundary: top, then bottom.
        s=slice(None,None,-1) if rev else slice(None)
        cc,ww,zz=[np.cumsum(a[s],axis=0) for a in (C,W,Z)]
        K=np.zeros_like(zz)
        for mu_i,w_i in zip(mu,weight): K+=w_i*pathmean(cc,ww,zz,w,mu_i,paired)
        assert np.min(K)>-1e-13 and np.max(K)<1+1e-13
        V=-np.diff(K,axis=0,prepend=np.ones_like(K[:1]))
        assert np.min(V)>=-2e-13
        emerging=(S*K[-1] if rev else 0)+np.sum(V*F[s],axis=0)
        ans.append(float(np.sum(emerging)))
    return dict(OLR=ans[0],ground_down=ans[1],ground_up=float(sum(S)))

def controls():
    # A nondegenerate four-rank example: explicit product = factored product;
    # rank scrambling independently per layer produces a different transmission.
    w=np.array([.3,.7]); cs=np.array([[.15,1.3],[.08,.7]]);ws=np.array([[.02,.16],[.09,1.5]])
    mu=.6;z=.07
    pairs=sum(w[i]*w[j]*np.exp(-(z+sum(cs[:,i])+sum(ws[:,j]))/mu) for i,j in product(range(2),repeat=2))
    own=pathmean(cs.sum(axis=0),ws.sum(axis=0),z,w,mu,'random')
    assert np.isclose(pairs,own,rtol=1e-14)
    wrong=np.prod([pathmean(c1,w1,0.,w,mu,'random') for c1,w1 in zip(cs,ws)])*np.exp(-z/mu)
    assert abs(own-wrong)>.001
    # No water: both overlap modes reduce exactly to the dry path.
    for met in ('random','comonotonic'):
        dry=pathmean(cs.sum(axis=0),ws.sum(axis=0)*0.,0.,w,mu,met)
        assert np.isclose(dry,np.dot(w,np.exp(-cs.sum(axis=0)/mu)))
    assert not np.isclose(pathmean(cs.sum(axis=0),ws.sum(axis=0),z,w,mu,'comonotonic'),own)
    return dict(explicit_product_rays=float(pairs),factorized=float(own),incorrect_per_layer_shuffle=float(wrong))

def delta(a,b):
    return {k:a[k]-b[k] for k in ('OLR','ground_down','ground_up')}

def run(q337,source,opt,h2op):
    q=earlier(q337)
    fields=('T','log10P','wavelengths','weights','log10k')
    carbon=q.read_hdf(opt/'CO2-k.h5',fields,q.PINS['CO2-k.h5'])
    ci=q.read_hdf(opt/'CO2-CO2-CIA.h5',('T','wavelengths','log10xs'),q.PINS['CO2-CO2-CIA.h5'])
    water=q.read_hdf(h2op,fields,PIN['H2O-k.h5'])
    cfields=('T','wavelengths','log10xs')
    tables={n:q.read_hdf(h2op.parent/n,cfields,PIN[n]) for n in ('H2O-H2O-CIA.h5','H2O-N2-CIA.h5')}
    out={'block':'Q339','method':'netCDF-direct, coherent-column product-of-path-averages + independent Planck integral, line-only and separate H2O-self/N2-only continuum','units':'W m^-2 unless stated','controls':controls(),'cases':{},'supported_physical_validation':False}
    for case in ('6hPa','500hPa'):
        P,T,H,ref=data(source,case);edges,pc,dp,t,h=native(P,T,H)
        r={'reference':ref,'reference_moist_minus_dry':delta(ref['moist'],ref['dry']),
           'layers':len(pc),'actual_surface_Pa':float(P[0]),'cold_pressure_mass_fraction':float(sum(dp[t<200])/sum(dp)),
           'line_lowP_clamped_layers':int(sum(pc<.1)),'line_lowP_clamped_mass_fraction':float(sum(dp[pc<.1])/sum(dp)),
           'states':{}}
        r['reference_moist_minus_dry_column_LW_cooling']=r['reference_moist_minus_dry']['OLR']+r['reference_moist_minus_dry']['ground_down']-r['reference_moist_minus_dry']['ground_up']
        for tag in ('dry','moist'):
            e,C,W,Z,w,col=absorption(q,carbon,water,ci,pc,t,dp,(h if tag=='moist' else 0.*h))
            F=q.planck(e,t);S=q.planck(e,[T[0]])[0];assert abs(sum(S)-q.SIG*T[0]**4)<.001
            if tag=='moist':
                r['h2o_column_kg_m2']=float(sum(col[:,2])*SPECIES_M[2]/NA*1e4)
            met=['random'] if tag=='dry' else ['random','comonotonic']
            for mode in met:
                cold_modes=(('no_cold',0.),('clamp',1.),('double',2.)) if mode=='random' else (('clamp',1.),)
                for label,cold in cold_modes:
                    key=tag+'_'+mode+'_'+label
                    z=Z*np.where(t[:,None]<200,cold,1.)
                    d=independent_flux(C,W,z,F,S,w,mode)
                    exact=ref[tag]; err=delta(d,exact)
                    r['states'][key]={'absolute':d,'minus_reference':err,
                       'both_absolute_within_5_W_m2':max(abs(err[k]) for k in ('OLR','ground_down'))<=5}
            if tag=='moist':
                part,mask=continuum_pair(tables,e,pc,t,h,col)
                extra=independent_flux(C,W,Z+sum(part.values()),F,S,w,'random')
                exact=ref['moist'];err=delta(extra,exact)
                r['states']['moist_self_N2_clamp']={'absolute':extra,'minus_reference':err,
                    'both_absolute_within_5_W_m2':max(abs(err[k]) for k in ('OLR','ground_down'))<=5}
                r['self_N2_continuum']={'omits_CO2':True,'black_ground_flux_spectral_centers_outside':float(np.sum(S[~mask])),
                    'minus_line_only':delta(extra,r['states']['moist_random_clamp']['absolute']),
                    'max_column_tau_by_component':{k:float(v.sum(axis=0).max()) for k,v in part.items()},
                    'included_spectral_cells':int(sum(mask))}
                r['moist_composition_H2O_lines_off_clamp']=independent_flux(C,0.*W,Z,F,S,w,'random')
        for mode,cold in [('random','no_cold'),('random','clamp'),('random','double'),('comonotonic','clamp'),('self_N2','clamp')]:
            a=r['states']['moist_'+mode+'_'+cold];dry=r['states']['dry_random_'+cold]['absolute']
            d=delta(a['absolute'],dry)
            a['moist_minus_dry']=d
            er=delta(d,r['reference_moist_minus_dry'])
            a['paired_effect_error']=er
            a['both_paired_errors_within_5_W_m2']=max(abs(er[k]) for k in ('OLR','ground_down'))<=5
        out['cases'][case]=r
    return out

def compare_candidate(qa,candidate_path):
    c=json.loads(candidate_path.read_text())
    assert c['block']=='Q339' and c['physical_domain_pass'] is False
    assert c['comparison_to_independent_LBL_not_measurement'] is True
    assert (c['xCO2'],c['g_m_s2'],c['wet_random_pairs'],c['wavelength_cells'])==(.953,3.72,64,607)
    err=[];deltaerr=[]; n=0
    mapping={'OLR':'OLR_W_m2','ground_down':'down_surface_W_m2','ground_up':'up_surface_W_m2'}
    labels={'no_cold':'no_cold','clamp_200K':'clamp','double_clamp_stress':'double'}
    def check(a,b,errs):
        e=abs(a-b)
        assert e<1e-6,(a,b,e)
        errs.append(e)
    for p in c['profiles']:
        r=qa['cases'][p['profile']]
        assert p['humidity_domain_physically_validated'] is False and p['live_change_permitted'] is False
        assert p['resulting_layers']==r['layers'] and p['line_pressure_clamped_layers']==r['line_lowP_clamped_layers']
        assert np.isclose(r['h2o_column_kg_m2'],p['column_diagnostics']['moist']['species_columns_kg_m2']['H2O'],rtol=1e-12)
        for tag in ('dry','moist'):
            for a,b in mapping.items():assert p['reference'][tag][b]==r['reference'][tag][a]
            for label,modes in p['cases'][tag].items():
                cold=labels[label]
                for mode,values in modes.items():
                    n+=1
                    if tag=='dry': state=r['states']['dry_random_'+cold]['absolute']
                    elif mode=='no_water_lines':state=r['moist_composition_H2O_lines_off_clamp']
                    elif mode=='random_partial_continuum':state=r['states']['moist_self_N2_clamp']['absolute']
                    else:state=r['states']['moist_'+mode+'_'+cold]['absolute']
                    true=r['reference'][tag]
                    for qa_name,cname in mapping.items():
                        check(state[qa_name],values[cname],err)
                        if qa_name!='ground_up':check(state[qa_name]-true[qa_name],values['signed_reference_error_W_m2'][cname],deltaerr)
                    assert values['down_top_W_m2']==0.0
                    check(state['OLR']+state['ground_down']-state['ground_up'],values['net_divergence_W_m2'],err)
                    assert abs(values['boundary_flux_identity_residual_W_m2'])<1e-6
                    assert values['both_absolute_reference_within5']==(max(abs(state[k]-true[k]) for k in ('ground_down','OLR'))<=5)
                    if tag=='moist':
                        d=delta(state,r['states']['dry_random_'+cold]['absolute'])
                        de=delta(d,r['reference_moist_minus_dry'])
                        pair=p['paired'][label][mode]
                        for qa_name,cname in list(mapping.items())[:2]:
                            check(d[qa_name],pair['moist_minus_dry_W_m2'][cname],deltaerr)
                            check(de[qa_name],pair['shift_minus_source_shift_W_m2'][cname],deltaerr)
                        assert pair['both_paired_errors_within5']==(max(abs(de[k]) for k in ('ground_down','OLR'))<=5)
        for label in ('dry_random_clamp','moist_random_clamp','moist_self_N2_clamp'):
            assert r['states'][label]['both_absolute_within_5_W_m2']==(label=='dry_random_clamp' or p['profile']=='6hPa')
    assert n==18,('expected complete publication incl partial continuum',n)
    print(f'PASS: {n} independently reconstructed profiles/modes, max absolute flux/budget discrepancy {max(err):.3g} W/m2; max paired or reference-difference discrepancy {max(deltaerr):.3g} W/m2.')
    return n,max(err),max(deltaerr)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q337',type=Path,required=True)
    a.add_argument('--netcdf',type=Path,required=True);a.add_argument('--optical',type=Path,required=True)
    a.add_argument('--water-k',type=Path,required=True);a.add_argument('--write',type=Path);a.add_argument('--compare',type=Path);a.add_argument('--candidate',type=Path)
    p=a.parse_args(); r=run(p.q337,p.netcdf,p.optical,p.water_k)
    if p.candidate: compare_candidate(r,p.candidate)
    if p.write: p.write.write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n')
    if p.compare:
        target=json.loads(p.compare.read_text())
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            elif type(a) is float: assert np.isclose(a,b,rtol=1e-11,atol=1e-9)
            else: assert a==b
        check(r,target)
    for c,x in r['cases'].items():
        print(c,len(x['states']),'cases, water kg/m2',x['h2o_column_kg_m2'],'reference',x['reference_moist_minus_dry'])
        for k,v in x['states'].items():print(k,*[round(v['absolute'][key],6) for key in ('OLR','ground_down')],v.get('both_paired_errors_within_5_W_m2',''))
