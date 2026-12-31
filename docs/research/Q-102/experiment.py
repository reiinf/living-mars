"""Reproducible bounded actual terrain/stock experiment, no live-world changes."""
from model import *

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write_npz(path,fields):
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
        for k,v in sorted(fields.items()):
            v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v))
            b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
    assert path.stat().st_size<=800000
    return dict(name=path.name,size=path.stat().st_size,sha256=sha(path),arrays={k:dict(shape=list(np.asarray(v).shape),sha256=hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()) for k,v in fields.items()})

def edge_ids(m,z,bank):
    return dict(max_relief=int(np.argmax(abs(z[m.l]-z[m.r]))),max_bank_gradient=int(np.argmax(abs(bank[m.l]-bank[m.r]))),both_wet=int(np.argmax(np.minimum(bank[m.l],bank[m.r]))),max_axial_arc=int(np.argmax(abs(q84.arc(m)))),zero_axial_arc=int(np.argmin(abs(q84.arc(m)))))

def init_pair(k,thermal=None,upper=(0.,0.),lower=(0.,0.),velocity=(0.,0.),eps=(0.,0.),zoff=0.,datum=0.,dry_case=False):
    """Use actual Q101 accessible conditional bank/geometry. No source stock beyond bank.
    Initial thermal/partition/wind perturbations conditional, not actual IX stocks.
    eps is an equal-area weighted finite redistribution per layer, not new dry gas.
    """
    m,z,dry,T,bank,support,ids=q101.inputs();pair=Pair(m,k);ids=pair.ids;z=z[ids]+zoff;dry=dry[ids].copy();T=T[ids].copy();bank=bank[ids].copy();support=support[ids]
    if dry_case:bank[:]=0
    if thermal is not None:T=np.asarray(thermal,float)
    for j in range(2):
        mass=eps[j]*min(pair.area*dry[:,j]);dry[:,j]+=np.array([mass,-mass])/pair.area
    c,e,n=q84.basis(pair);u=np.zeros((2,2,3))
    # Velocities oriented along the actual face (parallel transport to each center)
    for i in range(2):
        u[i]=q84.trans(np.broadcast_to(pair.normal[:,None,:],(1,2,3)),pair.mid,pair.xyz[i:i+1])[0]*np.array(velocity)[:,None]
    p0=replace(p,href=datum);Q=[];ground=[];budget=[]
    for i in range(2):
        if upper[i]<0 or lower[i]<0 or upper[i]+lower[i]>1:raise ValueError('finite seed fractions')
        q,s=q101.init(dry[i],T[i],bank[i],upper[i]);q[0,0]+=bank[i]*lower[i];q[0,5]+=bank[i]*lower[i];pp=col.q55.layer_params(q,p0)
        # If lower seed is nonzero, or enthalpy reference changed, initialize
        # both layer phases from actual Q101/Q49 rule at new weight and finite W.
        for j in range(2):
            sig=q[j,0];w=q[j,5];kind='ice' if T[i,j]<=th.TM else 'liquid';v=float(th.th.sat_v(np.array([T[i,j]]),np.array([sig]),np.array([w]),pp[j],kind)[0]);cond=w-v
            q[j,6]=v;q[j,7]=cond if kind=='liquid' else 0.
            q[j,4]=p0.cp*dry[i,j]*T[i,j]+v*th.phase_enthalpy(T[i,j],'vapour',p0)+(cond*th.phase_enthalpy(T[i,j],kind,p0) if cond else 0.)
            q[j,1:4]=sig*u[i,j];q[j,4]+=.5*sig*np.dot(u[i,j],u[i,j])
        q,_=col.q55.project(q,p0)
        s=col.ground.surface_state(bank[i]*(1-upper[i]-lower[i]),T[i,0],T[i,0],q101.M,p0,q101.CS,q101.CD);Q.append(q);ground.append(s[0]);budget.append(bank[i])
    Q=np.array(Q);ground=np.array(ground);assert np.max(abs(Q[:,:,5].sum(axis=1)+ground[:,0]-bank))<1e-12
    return Q,ground,z,pair,p0,np.array(bank),support

def run(k,name,seconds=1200.,dt=100.,omega=OMEGA,walls=True,work=True,**kw):
    q,ground,z,m,p0,bank,support=init_pair(k,**kw)
    q,a=geometry(q,z,p0);A=m.area
    sample=lambda q,a:dict(q=q.copy(),T=a['T'].copy(),E=a['E'].copy(),Pi=a['Pi'].copy(),h=a['h'].copy(),pressure_integral=a['PiInt'].copy(),J=q84.Jdensity(m,a['s'],a['u'],omega),species=constituent(q))
    S=[sample(q,a)]; L=[];times=[0.];t=0.
    while t<seconds:
        h=min(dt,seconds-t);q,d=step(q,z,m,h,omega,walls=walls,work=work,p0=p0);t+=h;q,a=geometry(q,z,p0);times.append(t);S.append(sample(q,a));L.append(d)
    state={k:np.array([x[k] for x in S]) for k in S[0]};led={k:np.array([x[k] for x in L]) for k in L[0]}
    # Long-double ledger with raw actual per-face data, separate from step checks.
    jd=np.sum(A[:,None].astype(np.longdouble)*(state['J'][-1].astype(np.longdouble)-state['J'][0]),axis=0);dts=np.diff(times).astype(np.longdouble)
    torque=np.stack([np.sum(dts[:,None]*led[k].sum(axis=1),axis=0,dtype=np.longdouble) for k in ('St','Si','wall')]);jerr=jd-torque.sum(axis=0)
    energy0=np.sum(A[:,None].astype(np.longdouble)*state['E'][0],dtype=np.longdouble);dE=np.sum(A[:,None].astype(np.longdouble)*(state['E'][-1].astype(np.longdouble)-state['E'][0]),dtype=np.longdouble)
    dH=state['species'][-1]-state['species'][0];dSpecies=np.sum(A[:,None,None].astype(np.longdouble)*dH,axis=0,dtype=np.longdouble);phase=np.sum(A[None,:,None,None].astype(np.longdouble)*led['phase_delta'],axis=(0,1),dtype=np.longdouble)
    jnorm=np.sum(A[:,None]*state['q'][0,:,:,0])*m.radius*400.;wNorm=max(1.,np.sum(A*bank));dNorm=np.sum(A[:,None]*state['species'][0,:,:,0]);wRel=float(abs(dSpecies[:,1:].sum())/wNorm);dRel=float(abs(dSpecies[:,0].sum())/dNorm)
    jRel=float(np.max(abs(jerr))/jnorm);eRel=float(abs(dE)/abs(energy0));inertialRel=float(abs(dE+omega*(sum(jd)-sum(torque[0])-sum(torque[2])))/max(1.,abs(energy0+omega*np.sum(A[:,None].astype(np.longdouble)*state['J'][0],dtype=np.longdouble))))
    phaseRes=float(np.max(abs(dSpecies-phase))/max(dNorm,wNorm));waterPhaseRes=float(np.max(abs(dSpecies[:,1:]-phase[:,1:]))/wNorm)
    assert max(wRel,dRel,jRel,eRel,inertialRel,phaseRes,waterPhaseRes)<2e-11
    H=np.array(state['q'][-1])-state['q'][0];W=led['work'];phi=led['phi'];ice=state['species'][... ,2]
    vals=dict(name=name,edge=k,ids=m.ids.tolist(),areas=A.tolist(),elev=z.tolist(),bank=bank.tolist(),support=support.tolist(),omega=omega,walls=walls,work=work,seconds=seconds,dt=dt,perturbation=kw,
        temperatureInitial=state['T'][0].tolist(),temperatureFinal=state['T'][-1].tolist(),windInitial=np.linalg.norm(state['q'][0,:,:,1:4]/state['q'][0,:,:,0,None],axis=-1).tolist(),windFinal=np.linalg.norm(state['q'][-1,:,:,1:4]/state['q'][-1,:,:,0,None],axis=-1).tolist(),
        transportedTotalKg=np.sum(dts[:,None]*led['F'][:,0],axis=0,dtype=float).tolist(),transportedSpeciesKg=np.sum(dts[:,None,None]*led['Fspecies'][:,0],axis=0,dtype=float).tolist(),grossSpeciesLtoR=np.sum(dts[:,None,None]*np.maximum(led['Fspecies'][:,0],0.),axis=0,dtype=float).tolist(),grossSpeciesRtoL=np.sum(dts[:,None,None]*np.maximum(-led['Fspecies'][:,0],0.),axis=0,dtype=float).tolist(),netPhaseSpeciesKg=np.asarray(phase,float).tolist(),iceInitial=ice[0].tolist(),iceFinal=ice[-1].tolist(),liquidInitial=state['species'][0,:,:,3].tolist(),liquidFinal=state['species'][-1,:,:,3].tolist(),
        pressureShiftPa=(state['Pi'][-1]-state['Pi'][0]).tolist(),interfaceShiftM=(state['h'][-1]-state['h'][0]).tolist(),movingWorkJ=np.sum(W*A[None,:],axis=0).tolist(),massPhiJ=np.sum(phi*A[None,:],axis=0).tolist(),torqueNms=np.asarray(torque,float).tolist(),angularChangeNms=np.asarray(jd,float).tolist(),
        residuals=dict(water=wRel,dry=dRel,rotatingEnergy=eRel,axial=jRel,inertial_minus_terrain_and_walls=inertialRel,phaseConstituent=phaseRes,waterPhase=waterPhaseRes,local_E=float(max(led['local_E'])),local_J=float(max(led['local_J'])),work_product=float(max(led['work_product'])),species_representation=float(max(led['species_representation'])),local_dry=float(max(led['local_dry']))),maxDonor=led['donor'].max(axis=0).tolist(),maxAcoustic=float(max(led['acoustic'])),iterations=int(led['iterations'].max()))
    spatial=dict(**state,**{'led_'+k:v for k,v in led.items()},time=times,z=z,area=A,ids=m.ids,xyz=m.xyz,normal=m.normal,length=m.length,mid=m.mid,bank=bank,ground=ground,support=support)
    return vals,spatial

def dry_parity(k):
    q,ground,z,m,p0,bank,support=init_pair(k,velocity=(2.7,-1.3),eps=(.006,-.003),dry_case=True);q,a=geometry(q,z,p0)
    x,d=step(q,z,m,57.,walls=False);x,b=geometry(x,z,p0);sn,Tn,un,r=q84.step(a['s'],a['T'],a['u'],z,m,57.)
    err=dict(s=max(abs(b['s']-sn).flat),T=max(abs(b['T']-Tn).flat),u=max(abs(b['u']-un).flat),E=max(abs(b['E']-q84.geom(sn,Tn,un,z)['E']).flat),F=max(abs(d['F']-r['F']).flat),FE=max(abs(d['FE']-r['FE']).flat),work=max(abs(d['work']-r['work']).flat),St=max(abs(d['St']-r['St']).flat),Si=max(abs(d['Si']-r['Si']).flat))
    torqueScale=max(1.,float(np.max(abs(d['FJP']))));err['StRelative']=err['St']/torqueScale;err['SiRelative']=err['Si']/torqueScale
    assert max(err['StRelative'],err['SiRelative'])<1e-12
    assert err['s']<1e-10 and err['T']<1e-9 and err['u']<1e-9 and err['E']<1e-5 and err['F']<1e-4 and err['FE']<100 and err['work']<1e-5
    return {k:float(v) for k,v in err.items()}

def q101_geom_parity(k):
    q,ground,z,m,p0,bank,support=init_pair(k,upper=(.5,.4),lower=(.2,.1),thermal=((240,195),(290,280)));q,a=geometry(q,z,p0);diff=[]
    for i in range(2):
        g=col.geometry(q[i],p0)
        diff.append([max(abs(g['T']-a['T'][i])),max(abs(g['pressure_integral']-a['PiInt'][i])),abs(g['z_interface']-a['h'][i]),max(abs(g['E']+G*z[i]*q[i,:,0]-a['E'][i]))])
    diff=np.max(diff,axis=0);assert np.max(diff)<1e-6;return diff.tolist()

def main():
    m,z,dry,T,bank,support,ids=q101.inputs();edges=edge_ids(m,z,bank);print(edges,flush=True)
    parity={str(k):dry_parity(k) for k in list(edges.values())+np.random.default_rng(1022026).choice(len(m.l),12,replace=False).tolist()};print('dry parity',max(v['T'] for v in parity.values()),flush=True)
    vertical={key:q101_geom_parity(k) for key,k in edges.items()}; print('vertical',vertical,flush=True)
    e=edges['max_bank_gradient'];b=edges['both_wet'];r=edges['max_relief']; cold=dict(thermal=((240.,195.),(290.,280.)),upper=(.6,0.),lower=(.25,.1),velocity=(-8.,14.),eps=(.003,-.002));cfg=[('dry_rest_walls',r,dict(seconds=300.,dry_case=True)),('dry_rest_raw_face',r,dict(seconds=100.,dry_case=True,walls=False)),('dry_pulse',r,dict(seconds=1200.,dry_case=True,eps=(.006,.004))),('wet_forward',e,dict(**cold)),('wet_dt_half',e,dict(**cold,dt=50.)),('wet_work_off',e,dict(**cold,work=False)),('wet_reverse',e,dict(**{**cold,'velocity':(8.,-14.)})),('wet_warm_to_cold',b,dict(thermal=((292.,280.),(230.,205.)),upper=(.65,.0),lower=(.2,.0),velocity=(5.,18.),eps=(.0,.002))),('wet_lower_deposition',b,dict(thermal=((290.,280.),(190.,205.)),upper=(.2,.0),lower=(.7,.0),velocity=(20.,8.),eps=(.0,.002)))]
    results=[];archive={}
    for name,k,opts in cfg:
        vals,spatial=run(k,name,**opts);archive[name]=write_npz(P/(name+'.npz'),spatial);results.append(vals)
        print(name,vals['windFinal'],vals['pressureShiftPa'],vals['netPhaseSpeciesKg'],vals['residuals'],flush=True)
    src=[D/'Q-101/model.py',D/'Q-84/experiment.py',D/'Q-78/experiment.py',D/'Q-73/experiment.py',D/'Q-66/sphere/core.py',D/'Q-49/sphere/core.py',D/'Q-49/sphere/thermo.py',D/'Q-45/thermo/thermo.py',D/'Q-53/mesh-320.npz',D/'Q-59/terrain-320.npz',D/'Q-62/column.py',D/'Q-55/column.py',P/'model.py',P/'experiment.py']
    (P/'results.json').write_text(json.dumps(dict(scope='isolated shared two-column two-layer face research, no IX or global weather',selectedEdge=edges,dryParityQ84=parity,geometryParityQ101=vertical,cases=results,archive=archive,sourceSHA={str(v.relative_to(D)):sha(v) for v in src}),indent=2,allow_nan=False)+'\n')

if __name__=='__main__':main()
