"""Independent cumulative and representative stage replay, actual scalar phase oracle."""
from model import *
from experiment import run,init,get_bank,sha,write_npz
from numpy.polynomial.legendre import leggauss

checks=0;maxima={};entropy={'valid':0,'skipped':0,'negative':0,'minimum':None};rootChecks=[]
def check(name,a,b,*,atol=0.,scale=None,rtol=0.):
    global checks
    a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)));denom=float(scale if scale is not None else max(1.,np.max(abs(b))))
    maxima[name]=max(err/denom if rtol else err,maxima.get(name,0.));checks+=int(max(a.size,b.size))
    if err>atol+rtol*denom:raise AssertionError((name,err,atol,rtol,denom))

def props(q,T,z,xyz,omega,radius,p0=p):
    s=q[:,:,0];w=q[:,:,5];v=q[:,:,6];liq=q[:,:,7];ice=(w-v)-liq;dry=s-w
    assert np.min(np.stack([dry,v,ice,liq]))>=-1e-11 and np.all(dry>0)
    u=q[:,:,1:4]/s[:,:,None];K=.5*np.sum(q[:,:,1:4]**2,axis=-1)/s
    H=CP*dry*T+v*th.phase_enthalpy(T,'vapour',p0)
    for C,kind in [(np.maximum(ice,0.),'ice'),(liq,'liquid')]:
        mask=C>1e-13
        if np.any(mask):H[mask]+=C[mask]*th.phase_enthalpy(T[mask],kind,p0)
    check('caloric_H',q[:,:,4],H+K,atol=2e-5)
    pi=G*s[:,1];pb=G*s.sum(axis=1);A=(R*dry+p0.Rv*v)*T;h=A[:,0]*np.log(pb/pi)/(G*s[:,0]);E=H+K+G*s*z[:,None]+np.column_stack((-pi*h,pi*h))
    partial=np.column_stack([pb,pi])*p0.Rv*v/(R*dry+p0.Rv*v);es=np.empty_like(T)
    for kind,mask in [('ice',T<=th.TM),('liquid',T>th.TM)]:
        if np.any(mask):es[mask]=th.psat(T[mask],kind)
    check('supersaturation',np.maximum(partial-es,0.),0.,atol=1e-7)
    cloud=ice+liq>1e-9
    if np.any(cloud):check('cloud_saturation',partial[cloud]/es[cloud],1.,atol=1e-8)
    J=radius*np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2]+omega*radius**2*np.sum(xyz[:,:2]**2,axis=1)[:,None]*s
    return dict(s=s,u=u,H=H,K=K,pb=pb,pi=pi,h=h,zi=z+h,A=A,E=E,J=J,stock=np.stack((dry,v,np.maximum(ice,0.),liq),axis=-1))

def div(n,l,r,F):
    out=np.zeros((n,)+F.shape[1:],dtype=np.longdouble);np.add.at(out,l,-F);np.add.at(out,r,F);return out

def same(n,l,r,v,w):
    out=np.zeros((n,)+v.shape[1:],dtype=np.longdouble);np.add.at(out,l,v);np.add.at(out,r,w);return out

def pt(v,a,b):return v-np.sum(v*b[:,None,:],axis=-1,keepdims=True)/(1+np.sum(a*b,axis=-1))[:,None,None]*(a+b)[:,None,:]
def oracle(q,T,z,m,omega):return props(q,T,z,m.xyz,omega,m.radius)

def cumulative(f,I,m,case):
    a=oracle(f['initial_q'],f['initial_T'],f['z'],m,case['omega']);b=oracle(f['final_q'],f['final_T'],f['z'],m,case['omega']);A=f['area'];l,r=m.l,m.r;n=m.n
    for k,j in [('E','E'),('h','h'),('J','J'),('stock','species')]:
        tol=1e-7 if k=='h' else 2e-5 if k=='E' else 1e-10 if k=='stock' else .5
        check('endpoint_'+k,a[k],f['initial_'+j],atol=tol);check('endpoint_'+k,b[k],f['final_'+j],atol=tol)
    fsp=I['integral_Fspecies'];raw=a['stock']+div(n,l,r,fsp)/A[:,None,None]+I['integral_phase_delta'];check('cumulative_species',raw,b['stock'],atol=2e-8)
    check('cumulative_mass',a['s']+div(n,l,r,I['integral_F'])/A[:,None],b['s'],atol=2e-8)
    W=I['integral_work'];Eexpect=a['E']+div(n,l,r,I['integral_FE'])/A[:,None]+np.column_stack((-W,W));check('cumulative_E',Eexpect,b['E'],atol=2e-4)
    Jexpect=a['J']+(div(n,l,r,I['integral_FJP']+I['integral_FJA'])+.5*same(n,l,r,I['integral_St']+I['integral_Si'],I['integral_St']+I['integral_Si']))/A[:,None];check('cumulative_J',Jexpect,b['J'],rtol=1e-11,scale=np.max(a['s'])*m.radius*400)
    check('cumulative_product',b['pi']*b['h']-a['pi']*a['h'],W+I['integral_phi'],atol=2e-6)
    check('paired_torque',I['integral_Si'].sum(axis=1),0.,rtol=1e-14,scale=max(1.,np.max(abs(I['integral_Si']))))
    check('phase_D',I['integral_phase_delta'][:,:,0],0.,atol=1e-12);check('phase_W',I['integral_phase_delta'][:,:,1:].sum(axis=-1),0.,atol=1e-10)
    check('finite_bank_init',f['initial_q'][:,:,5].sum(axis=1)+f['ground'],f['bank'],atol=1e-11)
    if case['name']=='source_off':assert np.count_nonzero(f['final_q'][:,:,5:])==0
    assert np.max(f['stats'][:,19:24])<=.2 and np.max(f['stats'][:,13])<=.5 and np.min(f['stats'][:,18])>=-1e-12
    if case['name']=='rest320':assert not np.any(f['stats'][:,14:16]) and case['maxWind']<1e-8

def replay_stage(f,fl,m,case,z):
    # Full geometry, shared edge operation reconstructed with independent
    # quadrature and np.add.at, not model.step/geometry. Cell ledger uses archived
    # fluxes to isolate roundoff from recomputation.
    l,r=m.l,m.r;n=m.n;A=m.area;xyz=m.xyz;mid=m.mid;normal=m.normal;L=m.length;omega=case['omega'];radius=m.radius;dt=float(fl['dt']);assert float(f['dt'])==dt
    C=np.linalg.norm(xyz[:,:2],axis=1);east=np.column_stack((-xyz[:,1],xyz[:,0],np.zeros(n)))/C[:,None];north=np.cross(xyz,east)
    a=oracle(f['pre_q'],f['pre_T'],z,m,omega);b=oracle(f['post_q'],f['post_T'],z,m,omega)
    gx,gw=leggauss(16);angle=gx[None,:]*L[:,None]/(2*radius);arcpos=np.cos(angle)[:,:,None]*mid[:,None,:]+np.sin(angle)[:,:,None]*np.cross(mid,normal)[:,None,:]
    arc=L*radius/2*(np.cross(arcpos,normal[:,None,:])[:,:,2]@gw)
    check('arc_cell_closure',div(n,l,r,arc),0.,rtol=1e-12,scale=max(abs(arc)))
    def logmean(a,b):return np.exp(np.log(a)[:,None]*(1-gx)/2+np.log(b)[:,None]*(1+gx)/2)@gw/2
    B=logmean(a['pb'][l],a['pb'][r]);Pface=logmean(a['pi'][l],a['pi'][r]);db=z[r]-z[l];di=a['zi'][r]-a['zi'][l];dp=a['A'][r]-a['A'][l];terrain=np.column_stack((B*db,np.zeros(len(db))));inter=Pface[:,None]*di[:,None]*np.array([-1.,1.]);parts=np.stack((dp,terrain,inter));scale=max(1.,float(np.max(abs(a['A']))))
    pf=.5*(a['A'][l]+a['A'][r]);jp=pf*arc[:,None];st=-terrain*arc[:,None];si=-inter*arc[:,None];torque_scale=scale*max(1.,np.max(abs(arc)))
    check('force_parts',parts,fl['forces'],atol=1e-6,rtol=1e-13,scale=scale);check('FJP',jp,fl['FJP'],atol=.01,rtol=1e-13,scale=torque_scale);check('St',st,fl['St'],atol=.01,rtol=1e-13,scale=torque_scale);check('Si',si,fl['Si'],atol=.01,rtol=1e-13,scale=torque_scale)
    src=.5*same(n,l,r,st+si,st+si);Jk=np.asarray(a['J'].astype(np.longdouble)+dt*(div(n,l,r,jp)+src)/A[:,None],float);rel=Jk-omega*radius**2*C[:,None]**2*a['s'];imp=-.5*dt*L[:,None,None]*parts.sum(axis=0)[:,:,None]*normal[:,None,:]
    dv=same(n,l,r,pt(imp,mid,xyz[l]),pt(imp,mid,xyz[r]))/A[:,None,None];cor=-2*omega*xyz[:,2,None]*a['s']*np.sum(a['u']*east[:,None,:],axis=-1);nk=np.sum((f['pre_q'][:,:,1:4]+dv)*north[:,None,:],axis=-1)+dt*cor
    uk=(rel[:,:,None]/(radius*C[:,None,None])*east[:,None,:]+nk[:,:,None]*north[:,None,:])/a['s'][:,:,None];ul=pt(uk[l],xyz[l],mid);ur=pt(uk[r],xyz[r],mid);uf=np.sum(.5*(ul+ur)*normal[:,None,:],axis=2);don=np.where(uf>=0,l[:,None],r[:,None]);idx=np.arange(2)[None,:];vel=np.where((uf>=0)[:,:,None],ul,ur);F=L[:,None]*uf*a['s'][don,idx];FE=L[:,None]*uf*(a['E'][don,idx]+pf);FS=F[:,:,None]*a['stock'][don,idx]/a['s'][don,idx,None];FJA=F*(radius*np.cross(mid[:,None,:],vel)[:,:,2]+omega*radius**2*(1-mid[:,2,None]**2))
    fs=max(L)*max(a['s'].flat)*400.;check('mass_flux',F,fl['F'],atol=.001,rtol=5e-13,scale=fs);check('energy_flux',FE,fl['FE'],atol=100.,rtol=5e-13,scale=max(L)*scale*400);check('constituent_flux',FS,fl['Fspecies'],atol=.001,rtol=5e-13,scale=fs);check('advective_J',FJA,fl['FJA'],atol=1e5,rtol=5e-13,scale=fs*radius*400)
    outgoing=dt*same(n,l,r,np.maximum(fl['Fspecies'],0),np.maximum(-fl['Fspecies'],0))/A[:,None,None];stocks=a['stock'];assert not np.any((stocks==0)&(outgoing>0));fractions=np.divide(outgoing,stocks,out=np.zeros_like(outgoing),where=stocks>0);assert np.max(fractions)<=.2
    raw=stocks+dt*div(n,l,r,fl['Fspecies'])/A[:,None,None];check('raw_species',raw,fl['rawstock'],atol=2e-10);check('raw_representation',raw,fl['rawconst'],atol=2e-9);check('phase_replay',b['stock']-fl['rawconst'],fl['phase_delta'],atol=1e-10)
    W=.5*(a['pi']+b['pi'])*(b['h']-a['h']);phi=.5*(a['h']+b['h'])*(b['pi']-a['pi']);check('W',W,fl['work'],atol=3e-6);check('phi',phi,fl['phi'],atol=3e-6)
    Eexp=a['E']+dt*div(n,l,r,fl['FE'])/A[:,None]+np.column_stack((-W,W));check('local_E',b['E'],Eexp,atol=3e-5)
    Jexp=a['J']+dt*(div(n,l,r,fl['FJP']+fl['FJA'])+.5*same(n,l,r,fl['St']+fl['Si'],fl['St']+fl['Si']))/A[:,None];check('local_J',b['J'],Jexp,rtol=1e-11,scale=max(a['s'].flat)*m.radius*400)
    # Q102 actual scalar lower work solve against vector result on at most 5
    # wet lower cells + 1 dry. This uses independent prior entrypoint exactly.
    rawq=f['post_q'].copy();rawq[:,:,6]=fl['rawconst'][:,:,1];rawq[:,:,7]=fl['rawconst'][:,:,3];Eprov=a['E']+dt*div(n,l,r,fl['FE'])/A[:,None];Pmid=.5*(a['pi']+b['pi']);hfac=np.log(b['pb']/b['pi'])/(G*b['s'][:,0]);Hfixed=Eprov[:,0]-b['K'][:,0]-G*z*b['s'][:,0]+Pmid*a['h']
    ids=np.flatnonzero(rawq[:,0,5]>0);ids=ids[np.linspace(0,len(ids)-1,min(len(ids),5),dtype=int)] if len(ids) else ids;dry=np.flatnonzero(rawq[:,0,5]==0);ids=np.r_[ids,dry[:1]]
    for i in ids:
        pp=col.q55.layer_params(rawq[i],p)[0];out,t,h,ni=q102.root_lower(rawq[i,0],pp,float(Hfixed[i]),b['pi'][i]-Pmid[i],hfac[i]);check('Q102_lower_T',t,f['post_T'][i,0],atol=1e-8);check('Q102_lower_h',h,b['h'][i],atol=1e-7);check('Q102_lower_phase',out[6:],f['post_q'][i,0,6:],atol=1e-10);rootChecks.append(ni)
    # Audit local phase entropy at the actual fixed column overburden and H;
    # raw partition sometimes has invalid frozen thermodynamics, recorded skip.
    changed=np.argwhere(np.max(abs(fl['phase_delta'][:,:,1:]),axis=2)>1e-10)
    for i,j in changed:
        pp=col.q55.layer_params(rawq[i],p)[j]
        try:before=float(th.entropy_pressure(rawq[i,j:j+1],pp)[0])
        except ValueError:entropy['skipped']+=1;continue
        after=float(th.entropy_pressure(f['post_q'][i,j:j+1],pp)[0]);gain=after-before;entropy['valid']+=1;entropy['minimum']=gain if entropy['minimum'] is None else min(entropy['minimum'],gain)
        if gain<-1e-7:entropy['negative']+=1


def scalar_project_test():
    q,z,m,p0,bank,*_=init(scenario='contrast');ix=np.unique(np.r_[np.flatnonzero(bank>0),np.random.default_rng(108).choice(m.n,24,False)]);test=q[ix].copy();test[:,:,4]+=np.random.default_rng(109).uniform(-4e4,4e4,test.shape[:2]);batch,_=geometry(test,z[ix],p0)
    for i in range(len(ix)):
        expected,T=col.q55.project(test[i],p0);check('Q55_scalar_phase',expected[:,6:],batch[i,:,6:],atol=1e-10);actual,Tp=geometry(test[i:i+1],z[ix[i:i+1]],p0);check('Q55_scalar_T',T,Tp['T'][0],atol=1e-8)
    return len(ix)

def main():
    r=json.loads((P/'results.json').read_text());archive=r['archive'];arrcount=0
    for source,h in r['sourceSHA'].items():assert sha(D/source)==h
    baseMesh=None;fineMesh=None
    for case in r['cases']:
        name=case['name'];packs={}
        for meta in archive[name]:
            path=P/meta['name'];assert path.stat().st_size==meta['size'] and sha(path)==meta['sha256'];f=np.load(path,allow_pickle=False);assert set(f.files)==set(meta['arrays']);arrcount+=len(f.files)
            for k,mm in meta['arrays'].items():assert list(f[k].shape)==mm['shape'] and hashlib.sha256(f[k].tobytes()).hexdigest()==mm['sha256']
            packs[meta['name']]=f
        level=2 if case['cells']==320 else 3;m,z,dry,T,u=q84.setup(level);cells=packs[name+'-cells.npz'];I=packs[name+'-integrals.npz']
        check('actual_MOLA',cells['z'],z);check('actual_area',cells['area'],m.area);check('actual_xyz',cells['xyz'],m.xyz)
        with np.load(D/f'Q-53/mesh-{m.n}.npz') as raw:check('actual_support',cells['support'],raw['validSupportFraction'])
        cumulative(cells,I,m,case)
        for j in range(len(case['sampledStages'])):replay_stage(packs[name+f'-stage{j}-cells.npz'],packs[name+f'-stage{j}-flux.npz'],m,case,z)
        if name=='wet320':baseMesh=cells
        if name=='wet1280':fineMesh=cells
        print('checked',name,flush=True)
    # Exact same water stock and dry mass per layer across two actual meshes.
    coarse=baseMesh['bank']*baseMesh['area'];fine=(fineMesh['bank']*fineMesh['area']).reshape(320,4).sum(axis=1);check('matched_parent_bank',coarse,fine,atol=.002)
    for k in ('initial_species',):
        m1=baseMesh['area']@baseMesh[k][:,:,0];m2=fineMesh['area']@fineMesh[k][:,:,0];check('matched_dry_layers',m1,m2,rtol=1e-13)
    scalar=scalar_project_test()
    # Different actual heldout thermal bank and negative rotation; datum invariance.
    cfg=dict(scenario='cold_cloud',seed=(.13,.37),eps=-.0037,seconds=173.,dt=67.,omega=-5.4e-5)
    held,fields,stage=run('independent_heldout',**cfg);datum,delta,_=run('datum',**cfg,zoff=100000.,datum=42000.);errs={}
    for k in ('final_T','final_h','final_species','final_Pi'):
        errs[k]=float(np.max(abs(fields[k]-delta[k])));assert errs[k]<2e-7
    uq=lambda f:f['final_q'][:,:,1:4]/f['final_q'][:,:,0,None];errs['velocity']=float(np.max(abs(uq(fields)-uq(delta))));assert errs['velocity']<1e-8
    # Guard invalid pressure coordinate, high donor/time, incomplete mesh and input mutation.
    guards=[];q,z,m,p0,*_=init(scenario='contrast');bad=q.copy();bad[0,0,1:4]+=m.xyz[0];badW=q.copy();badW[0,0,5]=-1
    pbad=replace(p,R=p.R+1.);pair=q102.Pair(m,17);zpair=z[pair.ids];qpair=q[pair.ids]
    for label,qq,zz,mesh,h,pp in [('negative_dt',q,z,m,-1.,p),('nan_dt',q,z,m,np.nan,p),('huge_dt',q,z,m,1e9,p),('radial',bad,z,m,10.,p),('negative_water',badW,z,m,10.,p),('unsupported_physics',q,z,m,10.,pbad),('incomplete_mesh',qpair,zpair,pair,10.,p)]:
        saved=qq.copy()
        try:step(qq,zz,mesh,h,p0=pp)
        except (ValueError,RuntimeError,ArithmeticError) as ex:guards.append((label,str(ex)))
        else:raise AssertionError(label)
        assert np.array_equal(saved,qq)
    # Actual guard adversary: all three outgoing incident faces each spends
    # 8% of the same wet donor. Each individually safe, combined 24% must fail.
    stocks=constituent(q);ix=int(np.argmax(q[:,0,5]));assert q[ix,0,5]>0
    F=np.zeros((len(m.l),2));Fs=np.zeros((len(m.l),2,4));idx=np.flatnonzero((m.l==ix)|(m.r==ix));assert len(idx)==3
    for k in idx:
        sign=1. if m.l[k]==ix else -1.;F[k,0]=sign*.08*m.area[ix]*q[ix,0,0];Fs[k,0]=sign*.08*m.area[ix]*stocks[ix,0]
    try:checked_donors(q,F,np.zeros_like(F),Fs,np.zeros_like(F),1.,m)
    except ValueError as ex:guards.append(('three_outgoing_faces_8pct_each',str(ex)))
    else:raise AssertionError('aggregate donor did not reject 24%')
    # Save only heldout endpoint and cumulative data (<800k), no duplicated stages.
    hold=[write_npz(P/'heldout-cells.npz',{k:v for k,v in fields.items() if not k.startswith('integral_')}),write_npz(P/'heldout-integrals.npz',{k:v for k,v in fields.items() if k.startswith('integral_')})]
    summary=dict(archiveCases=len(r['cases']),arrays=arrcount,assertedScalars=checks,maxima=maxima,scalarQ55Columns=scalar,scalarQ102WorkSolves=len(rootChecks),phaseEntropy=entropy,independentHeldout=held,gauge=errs,guards=guards,heldoutArchive=hold,sourceSHA={str(v.relative_to(D)):sha(v) for v in (P/'model.py',P/'experiment.py',P/'verify.py',P/'results.json')})
    (P/'verification.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print('verified',checks,'arrays',arrcount,'scalar',scalar,len(rootChecks),'phaseEntropy',entropy,'gauge',errs,flush=True)
if __name__=='__main__':main()
