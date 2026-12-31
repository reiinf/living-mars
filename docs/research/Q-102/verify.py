"""Independent archive ledger from raw q, mesh, thermodynamic laws and edge geometry.
No calls to model.geometry/step in the archived replay. New heldout runs separately.
"""
from model import *
from experiment import run,init_pair,write_npz,sha
from numpy.polynomial.legendre import leggauss

checks=0
maxima={}
def check(name,a,b,*,atol=0.,scale=None,rtol=0.):
    global checks
    a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)))
    denom=float(scale if scale is not None else max(1.,np.max(abs(b))))
    maxima[name]=max(err/denom if rtol else err,maxima.get(name,0.));checks+=int(max(a.size,b.size))
    if err>atol+rtol*denom:raise AssertionError((name,err,atol,rtol,denom))

def props(q,T,z,xyz,omega,radius):
    s=q[:,:,0];w=q[:,:,5];v=q[:,:,6];liq=q[:,:,7];ice=(w-v)-liq;dry=s-w
    assert np.min(np.stack([dry,v,ice,liq]))>=-1e-12 and np.all(dry>0)
    u=q[:,:,1:4]/s[:,:,None];K=.5*np.sum(q[:,:,1:4]**2,axis=-1)/s
    H=CP*dry*T+v*th.phase_enthalpy(T,'vapour',p)
    for i,j in np.ndindex(T.shape):
        if ice[i,j]>1e-13:H[i,j]+=ice[i,j]*th.phase_enthalpy(T[i,j],'ice',p)
        if liq[i,j]>0:H[i,j]+=liq[i,j]*th.phase_enthalpy(T[i,j],'liquid',p)
    check('caloric_H',q[:,:,4],H+K,atol=2e-5)
    pi=G*s[:,1];pb=G*s.sum(axis=1);A=(R*dry+p.Rv*v)*T;h=A[:,0]*np.log(pb/pi)/(G*s[:,0]);E=H+K+G*s*z[:,None]+np.column_stack((-pi*h,pi*h))
    partial=np.column_stack([pb,pi])*p.Rv*v/(R*dry+p.Rv*v)
    es=np.array([[float(th.psat(T[i,j],'ice' if T[i,j]<=th.TM else 'liquid')) for j in range(2)] for i in range(2)])
    check('supersaturation',np.maximum(partial-es,0.),0.,atol=1e-8)
    cloud=ice+liq>1e-9
    if np.any(cloud):check('cloud_saturation',partial[cloud]/es[cloud],1.,atol=1e-8)
    J=radius*np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2]+omega*radius**2*(1-xyz[:,2,None]**2)*s
    return dict(s=s,u=u,H=H,K=K,pb=pb,pi=pi,h=h,zi=z+h,A=A,E=E,J=J,stock=np.stack((dry,v,np.maximum(ice,0.),liq),axis=-1))

def pt(v,a,b):return v-np.sum(v*b,axis=-1,keepdims=True)/(1+float(a@b))*(a+b)
def replay(fields,case):
    f={k:np.asarray(v) for k,v in fields.items()};m,zall,dry,T,bank,support,ids=q101.inputs();k=case['edge'];actual=np.array([m.l[k],m.r[k]])
    check('source_ids',f['ids'],actual);check('source_area',f['area'],m.area[actual]);check('source_z',f['z'],zall[actual]);check('source_xyz',f['xyz'],m.xyz[actual]);check('source_bank',f['bank'],bank[actual] if not case['perturbation'].get('dry_case') else np.zeros(2));check('source_support',f['support'],support[actual])
    A=f['area'];z=f['z'];xyz=f['xyz'];mid=f['mid'][0];normal=f['normal'][0];length=f['length'][0];omega=case['omega'];radius=m.radius
    q=f['q'];T=f['T'];C=np.linalg.norm(xyz[:,:2],axis=1);east=np.column_stack((-xyz[:,1],xyz[:,0],np.zeros(2)))/C[:,None];north=np.cross(xyz,east)
    # Independent quadrature of the Killing-vector arc, not closed form used in model.
    gx,gw=leggauss(32);arcpos=np.cos(gx*length/(2*radius))[:,None]*mid+np.sin(gx*length/(2*radius))[:,None]*np.cross(mid,normal)
    arc=length*radius/2*(np.cross(arcpos,normal)[:,2]@gw)
    def logmean(a,b):return np.exp(np.log(a)*(1-gx)/2+np.log(b)*(1+gx)/2)@gw/2
    old=props(q[0],T[0],z,xyz,omega,radius);p0=old
    for k,dt in enumerate(np.diff(f['time'])):
        a=old;b=props(q[k+1],T[k+1],z,xyz,omega,radius);old=b
        # Force partition from independently integrated pressure path.
        B=logmean(*a['pb']);Pmid=logmean(*a['pi']);db=z[1]-z[0];di=a['zi'][1]-a['zi'][0];dp=a['A'][1]-a['A'][0];terrain=np.array([B*db,0.]);inter=Pmid*di*np.array([-1.,1.]);parts=np.stack((dp,terrain,inter));scale=max(1.,float(np.max(abs(a['A']))))
        check('part_pressure',parts,f['led_forces'][k,:,0],atol=1e-6,rtol=1e-13,scale=scale)
        pf=a['A'].mean(axis=0);jp=pf*arc;st=-terrain*arc;si=-inter*arc
        wall=np.array([a['A'][0]*arc,-a['A'][1]*arc]) if case['walls'] else np.zeros((2,2))
        torque_scale=scale*max(1.,abs(arc));check('pressure_arc_torque',jp,f['led_FJP'][k,0],atol=.01,rtol=1e-13,scale=torque_scale);check('terrain_torque',st,f['led_St'][k,0],atol=.01,rtol=1e-13,scale=torque_scale);check('interface_torque',si,f['led_Si'][k,0],atol=.01,rtol=1e-13,scale=torque_scale);check('wall_torque',wall,f['led_wall'][k],atol=.01,rtol=1e-13,scale=torque_scale);check('paired_internal_torque',si.sum(),0.,atol=1e-8)
        # Reconstruct kick and transport using independent Cartesian operations.
        sign=np.array([-1.,1.])[:,None];Jk=a['J']+dt*(sign*jp+.5*(st+si)+wall)/A[:,None];rel=Jk-omega*radius**2*C[:,None]**2*a['s'];imp=-.5*dt*length*parts.sum(axis=0)[:,None]*normal
        delta=np.array([pt(imp,mid,xyz[i]) for i in range(2)])/A[:,None,None]
        cor=-2*omega*xyz[:,2,None]*a['s']*np.sum(a['u']*east[:,None,:],axis=-1)
        nk=np.sum((q[k,:,:,1:4]+delta)*north[:,None,:],axis=-1)+dt*cor
        uk=(rel[:,:,None]/(radius*C[:,None,None])*east[:,None,:]+nk[:,:,None]*north[:,None,:])/a['s'][:,:,None]
        uface=np.array([pt(uk[i],xyz[i],mid) for i in range(2)]);uf=uface.mean(axis=0)@normal;don=np.where(uf>=0.,0,1);idx=np.arange(2);vel=uface[don,idx];F=length*uf*a['s'][don,idx];FE=length*uf*(a['E'][don,idx]+pf);FS=F[:,None]*a['stock'][don,idx]/a['s'][don,idx,None];FJA=F*(radius*np.cross(mid,vel)[:,2]+omega*radius**2*(1-mid[2]**2))
        # Scale cancellation near rest by dimensional face scale, not tiny result.
        check('mass_flux',F,f['led_F'][k,0],atol=5e-5,rtol=2e-13,scale=length*max(1.,np.max(a['s']))*400)
        check('energy_flux',FE,f['led_FE'][k,0],atol=30.,rtol=2e-13,scale=length*scale*400)
        check('constituent_flux',FS,f['led_Fspecies'][k,0],atol=5e-5,rtol=2e-13,scale=length*max(1.,np.max(a['s']))*400)
        check('advective_J',FJA,f['led_FJA'][k,0],atol=1e5,rtol=2e-13,scale=length*max(1.,np.max(a['s']))*400*radius*400)
        # Raw budget computed from archived fluxes (independent of tiny quadrature differences).
        raw=a['stock']+dt*sign[:,:,None]*f['led_Fspecies'][k,0]/A[:,None,None]
        assert np.min(raw)>=-1e-12
        check('raw_budget',raw,f['led_rawstock'][k],atol=1e-10)
        rawconst=f['led_rawconst'][k];check('raw_representation',raw,rawconst,atol=1e-9)
        delta=b['stock']-rawconst;check('phase_delta',delta,f['led_phase_delta'][k],atol=1e-10);check('phase_D',delta[:,:,0],0.,atol=1e-12);check('phase_W',delta[:,:,1:].sum(axis=-1),0.,atol=1e-10)
        W=.5*(a['pi']+b['pi'])*(b['h']-a['h']) if case['work'] else np.zeros(2);phi=.5*(a['h']+b['h'])*(b['pi']-a['pi'])
        check('interface_work',W,f['led_work'][k],atol=2e-6);check('interface_phi',phi,f['led_phi'][k],atol=2e-6)
        if case['work']:check('product_identity',b['pi']*b['h']-a['pi']*a['h'],W+phi,atol=2e-6)
        expectedE=a['E']+dt*sign*f['led_FE'][k,0]/A[:,None]+np.column_stack((-W,W));check('local_E',b['E'],expectedE,atol=3e-5)
        expectedJ=a['J']+dt*(sign*(f['led_FJP'][k,0]+f['led_FJA'][k,0])+.5*(f['led_St'][k,0]+f['led_Si'][k,0])+f['led_wall'][k])/A[:,None]
        check('local_J',b['J'],expectedJ,rtol=1e-11,scale=max(a['s'].flat)*radius*400)
        check('independent_P',b['A'],f['pressure_integral'][k+1],atol=1e-7);check('independent_h',b['h'],f['h'][k+1],atol=1e-8);check('independent_E',b['E'],f['E'][k+1],atol=3e-5)
        check('finite_bank_initial',q[0,:,:,5].sum(axis=1)+f['ground'][:,0],f['bank'],atol=1e-12)
    # Area-weighted closed pair dry/water stocks with unchanged finite ground.
    state=lambda x:np.sum(A[:,None,None].astype(np.longdouble)*x['stock'],axis=(0,1),dtype=np.longdouble)
    check('aggregate_dry',state(old)[0],state(p0)[0],rtol=1e-12);check('aggregate_water',sum(state(old)[1:]),sum(state(p0)[1:]),rtol=1e-12)


def main():
    r=json.loads((P/'results.json').read_text());archive=r['archive'];arrcount=0
    for source,h in r['sourceSHA'].items():assert sha(D/source)==h
    for case in r['cases']:
        name=case['name'];meta=archive[name];path=P/meta['name'];assert path.stat().st_size==meta['size'] and sha(path)==meta['sha256'];f=np.load(path,allow_pickle=False);assert set(f.files)==set(meta['arrays']);arrcount+=len(f.files)
        for k,m in meta['arrays'].items():assert list(f[k].shape)==m['shape'] and hashlib.sha256(f[k].tobytes()).hexdigest()==m['sha256']
        replay(f,case)
    # Heldout non-divisible negative omega + water and terrain datum tests.
    cfg=dict(thermal=((203.,290.),(288.,208.)),upper=(.23,.37),lower=(.31,.04),velocity=(11.2,-4.7),eps=(-.0035,.0012),seconds=191.,dt=73.,omega=-4.5e-5)
    base,baseArr=run(173,'independent_heldout',**cfg);datum,datumArr=run(173,'datum',**cfg,zoff=100000.,datum=42000.);err={}
    for k in ('T','h','species','Pi'):
        err[k]=float(np.max(abs(baseArr[k]-datumArr[k])));assert err[k]<2e-7
    uq=lambda x:x['q'][:,:,:,1:4]/x['q'][:,:,:,0,None];err['velocity']=float(np.max(abs(uq(baseArr)-uq(datumArr))));assert err['velocity']<1e-9
    # Causal lower/upper opposite winds at heldout pair and nonzero parcel movement.
    assert np.max(abs(baseArr['led_F']))>0 and max(abs(np.asarray(base['pressureShiftPa'])))>0
    # Thermal support derivative bound diagnostics over existing 155–310 K branch.
    lt=[];cp=[]
    for k,tt in [('ice',np.linspace(p.Tmin,th.TM,2049)),('liquid',np.linspace(th.TM,p.Tmax,2049))]:
        lt.append(float(np.min(th.th.latent(tt,k,p))));cp.append(float(np.min(th.phase_cp(tt,k,p))));assert min(lt)>1e6 and min(cp)>0
    ratio=max(R/CP,p.Rv/p.cpv,p.Rv*p.Tmax/min(lt));assert ratio*1.5<.5
    # Fail closed invalid controls, stock, trace and tangent geometry. Original input unchanged.
    q,_,z,m,p0,_,_=init_pair(242,thermal=((240.,195.),(290.,280.)),upper=(.6,0.),lower=(.25,.1),velocity=(-8.,14.));guards=[]
    for label,bad,dt in [('negative_dt',q,-1.),('nan_dt',q,np.nan),('huge_dt',q,1e9),('negative_water',q.copy(),10.),('radial',q.copy(),10.),('trace_exceed',q.copy(),10.)]:
        if label=='negative_water':bad[0,0,5]=-1
        if label=='radial':bad[0,0,1:4]+=m.xyz[0]
        if label=='trace_exceed':bad[0,0,5]=.5*bad[0,0,0];bad[0,0,6]=bad[0,0,7]=0.
        before=bad.copy()
        try:step(bad,z,m,dt)
        except (ValueError,RuntimeError,ArithmeticError) as e:guards.append((label,str(e)))
        else:raise AssertionError(label)
        assert np.array_equal(before,bad)
    heldoutFile=write_npz(P/'heldout.npz',baseArr)
    summary=dict(archiveCases=len(r['cases']),arrays=arrcount,assertedScalars=checks,maxima=maxima,independentHeldout=base,gaugeError=err,latentMin=lt,heatCapacityMin=cp,conservativeSampledContractionRatio=ratio*1.5,guards=guards,heldoutArchive=heldoutFile,sourceSHA={str(v.relative_to(D)):sha(v) for v in (P/'model.py',P/'experiment.py',P/'verify.py',P/'results.json')})
    (P/'verification.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print('verified',checks,'archive arrays',arrcount,'gauge',err,'guards',guards,flush=True)
if __name__=='__main__':main()
