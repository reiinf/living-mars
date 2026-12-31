"""Reproduce all-stage exact digests and audit raw shared-face books independently."""
import hashlib,json,math,dataclasses
from pathlib import Path
import numpy as np
import accelerated as opt
import run as r
m=opt.m;HERE=Path(__file__).resolve().parent
D=json.loads((HERE/'results.json').read_text());count=0;worst={}
def ck(x,msg):
    global count
    assert x,msg;count+=1
def err(a,b,tol,k):
    z=float(np.max(np.abs(np.asarray(a)-np.asarray(b)),initial=0));worst[k]=max(worst.get(k,0.),z);ck(z<=tol,(k,z,tol))
def sha(b):return hashlib.sha256(b).hexdigest()
def exact(a,b,k):
    ck(np.asarray(a).dtype==np.asarray(b).dtype and np.shape(a)==np.shape(b) and np.asarray(a).tobytes()==np.asarray(b).tobytes(),k)
def species(q):
    s=q[:,:,0];w=q[:,:,5];v=q[:,:,6];l=q[:,:,7]
    return np.stack((s-w,v,np.maximum((w-v)-l,0.),l),axis=2)
def closed_scatter(n,l,rr,F):
    d=np.zeros((n,)+F.shape[1:],dtype=np.float64);np.add.at(d,l,-F);np.add.at(d,rr,F);return d
def source_scatter(n,l,rr,F):
    d=np.zeros((n,)+F.shape[1:],dtype=np.longdouble);np.add.at(d,l,F*.5);np.add.at(d,rr,F*.5);return d
for f,h in D['sourceSHA'].items():ck(sha((HERE.parent/f).read_bytes())==h,'source hash')
for name,v in D['cases'].items():
    for a in v['archive']:
        path=HERE/a['name'];ck(path.stat().st_size==a['size'] and a['size']<800000 and sha(path.read_bytes())==a['sha256'],'archive file')
        with np.load(path)as z:
            ck(set(z.files)==set(a['arrays']),'archive fields')
            for k,rec in a['arrays'].items():
                ck(list(z[k].shape)==rec['shape'] and sha(z[k].tobytes())==rec['sha256'],'archive array')
    if v['original_Q108_archive']:
        for f,h in v['original_Q108_archive'].items():ck(sha((opt.Q108/f).read_bytes())==h,'original hash')
    else:ck(name=='source_off1280','only new heldout path')
    with np.load(HERE/(name+'-cells.npz'))as b:
        A=b['area'];xyz=b['xyz'];z=b['z'];l=b['edge_left'].astype(int);rr=b['edge_right'].astype(int);N=len(A)
        ck(len(l)==N*3//2 and len(rr)==len(l),'sphere')
        for side in ('initial','final'):
            q=b[side+'_q'];T=b[side+'_T'];sp=species(q);s=sp.sum(axis=2);vv=sp[:,:,1];sd=sp[:,:,0];u=q[:,:,1:4]/q[:,:,0,None]
            Pi=m.G*q[:,1,0];Pb=m.G*q[:,:,0].sum(axis=1)
            h=(m.p.R*sd[:,0]+m.p.Rv*vv[:,0])*T[:,0]/(m.G*q[:,0,0])*np.log(Pb/Pi)
            E=q[:,:,4]+m.G*z[:,None]*q[:,:,0]+np.column_stack((-Pi*h,Pi*h))
            err(sp,b[side+'_species'],1e-12,'independent species')
            err(Pi,b[side+'_Pi'],1e-12,'independent Pi');err(h,b[side+'_h'],1e-10,'independent h')
            err(E,b[side+'_E'],6e-7,'independent E')
            ck(np.min(sp)>=0 and np.all(T>=155) and np.all(T<=310),'bounded state')
        for st in [a['name'] for a in v['archive']if '-stage' in a['name'] and a['name'].endswith('-cells.npz')]:
            idx=int(st.split('-stage')[-1].split('-')[0]);fs=st.replace('-cells.npz','-flux.npz')
            with np.load(HERE/st)as s,np.load(HERE/fs)as f:
                h=float(s['dt']);pre=s['pre_q'];post=s['post_q']
                pred=species(pre)+h*closed_scatter(N,l,rr,f['Fspecies'])/A[:,None,None]
                err(pred,f['rawstock'],2e-12,'shared finite species')
                err(species(post)-f['rawconst'],f['phase_delta'],2e-12,'phase delta')
                err(pre[:,:,0]+h*closed_scatter(N,l,rr,f['F'])/A[:,None],post[:,:,0],2e-12,'shared layer stock')
                E=s['pre_E']+h*closed_scatter(N,l,rr,f['FE'])/A[:,None]+np.column_stack((-f['work'],f['work']))
                err(E,s['post_E'],4e-6,'shared local energy')
                J=np.asarray(s['pre_J'],np.longdouble)+h*(closed_scatter(N,l,rr,f['FJP']+f['FJA']).astype(np.longdouble)+source_scatter(N,l,rr,f['St'])+source_scatter(N,l,rr,f['Si']))/A[:,None]
                # Independent relative axis scale, not a local extrapolation.
                err((s['post_J']-J)/(post[:,:,0]*3389500.*400.),0,1e-11,'shared relative axial')
                product=s['post_Pi']*s['post_h']-s['pre_Pi']*s['pre_h']-f['work']-f['phi']
                err(product,0,2e-6,'pressure work product')
                if v['original_Q108_archive']:
                    with np.load(opt.Q108/st)as o,np.load(opt.Q108/fs)as of:
                        for k in s.files:exact(s[k],o[k],('archived Q108 stage',name,idx,k))
                        for k in f.files:exact(f[k],of[k],('archived Q108 flux',name,idx,k))
        # Pack is lossless snapshot of exact physical state. Independent scalar
        # construction of eight fields, no geometry interpolation.
        final=b['final_q'];u=final[:,:,1:4]/final[:,:,0,None];sp=species(final)
        expected=np.column_stack((b['final_T'],b['final_Pi'],b['final_h'],sp[:,:,1:].sum(axis=(1,2)),sp[:,:,2:].sum(axis=(1,2)),np.sqrt(np.sum(u*u,axis=2))))
        exact(expected,b['packet'],'packed snapshot')
        ck(sha(expected.tobytes())==v['snapshot']['snapshot_sha'] and expected.nbytes==v['snapshot']['raw_bytes'],'packet SHA size')
        for k in ('pack_ns','compress_ns','decompress_ns'):ck(len(v['snapshot'][k])==128 and min(v['snapshot'][k])>0,'snapshot timing')
        initial=spec0=species(b['initial_q']);finalspec=species(final)
        w0=np.sum(A[:,None]*spec0[:,:,1:].sum(axis=2),dtype=np.longdouble)+np.sum(A*b['ground'],dtype=np.longdouble)
        w1=np.sum(A[:,None]*finalspec[:,:,1:].sum(axis=2),dtype=np.longdouble)+np.sum(A*b['ground'],dtype=np.longdouble)
        E0=np.sum(A[:,None].astype(np.longdouble)*b['initial_E'],dtype=np.longdouble)
        E1=np.sum(A[:,None].astype(np.longdouble)*b['final_E'],dtype=np.longdouble)
        err((w1-w0)/max(1.,w0),0,2e-11,'global finite water')
        err((E1-E0)/abs(E0),0,2e-11,'global rotating energy')
        D0=np.sum(A[:,None]*spec0[:,:,0],dtype=np.longdouble);D1=np.sum(A[:,None]*finalspec[:,:,0],dtype=np.longdouble)
        err((D1-D0)/D0,0,2e-11,'global dry')
        if name.startswith('source_off')or name=='rest320':ck(np.count_nonzero(final[:,:,5])==0,'zero atmospheric water')
        # Renew actual Q108 + optimized trajectory and match all stage hashes.
        inp=opt.x.init(level=v['level'],scenario=v['scenario'])
        with opt.exact_session(inp[3]):test=r.trajectory(inp,v['seconds'],v['dt'],digest=True)
        ck(test['stage_hashes']==v['stage_hashes'] and test['final_sha']==v['final_sha'],'all actual stage digest replay')
        exact(test['final']['q'],b['final_q'],'replayed final raw state')
    for meth in ('baseline','candidate'):
        vv=v['measurements'][meth];ck(len(vv)==3,'timing triplicate')
        for key in ('total_cpu_s','step_cpu_s','geometry_cpu_s','wall_s'):
            ck(min(x[key]for x in vv)>0,'positive timing')
            err(np.median([x[key]for x in vv]),v['medians'][meth][key],1e-14,'median')
    err(v['medians']['candidate']['total_cpu_s']/v['medians']['baseline']['total_cpu_s'],v['total_ratio'],1e-14,'ratio')
# Independently held-out exact Q49 projection states, including all-dry vector,
# mixed saturated cold/warm, triple-point, alternative href. Source/dry/offset
# shortcuts guarded; no unsupported parameter opens accelerated path.
rng=np.random.default_rng(1183);held=0
for datum in (0.,42000.,-7000.):
    p=dataclasses.replace(m.p,href=datum)
    batches=[]
    for mode in ('dry','mix','cloud','huge'):
        n=47;s=rng.uniform(30.,240.,n)
        if mode=='huge':s*=1e9
        T=rng.uniform(157.,308.,n);T[0:3]=[155.,273.16,310.]
        W=s*rng.uniform(.0001,.01,n) if mode in('mix','cloud') else np.zeros(n)
        if mode=='mix':W[::2]=0
        q=np.zeros((n,8));q[:,0]=s;q[:,5]=W
        u=rng.normal(size=(n,3))*2;q[:,1:4]=s[:,None]*u
        for kind,mask in [('ice',T<=m.th.TM),('liquid',T>m.th.TM)]:
            v=m.th.th.sat_v(T[mask],s[mask],W[mask],p,kind)
            c=W[mask]-v;q[mask,6]=v;q[mask,7]=c if kind=='liquid' else 0
            E=p.cp*(s[mask]-W[mask])*T[mask]+v*m.th.phase_enthalpy(T[mask],'vapour',p)+c*m.th.phase_enthalpy(T[mask],kind,p)
            q[mask,4]=E+.5*s[mask]*np.sum(u[mask]**2,axis=1)
        batches.append(q)
    originals=[opt.BASE_EQ(q,p)for q in batches]
    pp=dataclasses.replace(p,cpv=p.cpv+10.)
    other=opt.BASE_EQ(batches[1],pp)
    with opt.exact_session(p,probe=True) as calls:
        for q,(a,b) in zip(batches,originals):
            x,t=m.th.equilibrium(q,p);exact(x,a,'heldout q');exact(t,b,'heldout temperature');held+=len(q)
        o,t=m.th.equilibrium(batches[1],pp);exact(o,other[0],'other p fallback');exact(t,other[1],'other p T')
        ck(calls['offsetFallback']>0 and calls['offsetHits']>0,'scoped identity')
        try:
            with opt.exact_session(p):pass
        except RuntimeError:ck(True,'nested prohibited')
        else:raise AssertionError('nested')
        q=batches[0].copy();q[0,0]=-1
        try:m.th.equilibrium(q,p)
        except ValueError:ck(True,'negative stock still rejected')
        else:raise AssertionError('bad stock')
    ck(m.step is opt.BASE_STEP and m.geometry is opt.BASE_GEOMETRY and m.th.equilibrium is opt.BASE_EQ and opt.PARAMS.vapour_offset is opt.BASE_OFFSET,'restored')
try:
    with opt.exact_session(m.p):raise RuntimeError('sentinel')
except RuntimeError as e:ck(str(e)=='sentinel','scope error')
ck(m.step is opt.BASE_STEP and m.th.equilibrium is opt.BASE_EQ,'restored on exception')
try:
    with opt.exact_session(dataclasses.replace(m.p,g=m.p.g*2)):pass
except ValueError:ck(True,'unsupported physical parameters')
else:raise AssertionError('p mismatch')
# Actual step guard dry and wet, radial/invalid time and out-of-domain phase.
inp=opt.x.init(level=2,scenario='cold_cloud',seed=(.13,.37),eps=-.0037,omega=-5.4e-5,datum=42000.);q,z,mesh,p=inp[:4]
bad=[(q,-1.),(q,1e6),(q.copy(),67.)];bad[-1][0][0,0,1:4]+=bad[-1][0][0,0,0]*mesh.xyz[0]
for w,dt in bad:
    try:opt.BASE_STEP(w,z,mesh,dt,-5.4e-5,p0=p)
    except ValueError as ex:msg=str(ex)
    else:raise AssertionError('baseline expected guard')
    with opt.exact_session(p):
        try:m.step(w,z,mesh,dt,-5.4e-5,p0=p)
        except ValueError as e:ck(str(e)==msg,'same original step guard')
        else:raise AssertionError('candidate expected guard')
q0=q.copy();q1=q.copy()
for dt in (67.,67.,39.):
    q0,d0=opt.BASE_STEP(q0,z,mesh,dt,-5.4e-5,p0=p)
    with opt.exact_session(p):q1,d1=m.step(q1,z,mesh,dt,-5.4e-5,p0=p)
    exact(q0,q1,'actual heldout rotating datum q')
    ck(r.hash_fields(d0)==r.hash_fields(d1),'actual heldout ledger')
(HERE/'verification.json').write_text(json.dumps(dict(assertions=count,heldout_phase_rows=held,errors=worst,results_sha=sha((HERE/'results.json').read_bytes())),indent=2,sort_keys=True,allow_nan=False)+'\n')
print(count,held,worst)
