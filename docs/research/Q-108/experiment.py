"""Bounded full-sphere trials and compact complete cumulative ledger."""
from model import *
import time

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write_npz(path,fields):
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
        for k,v in sorted(fields.items()):
            v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v))
            b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
    assert path.stat().st_size<=800000,(path,path.stat().st_size)
    return dict(name=path.name,size=path.stat().st_size,sha256=sha(path),arrays={k:dict(shape=list(np.asarray(v).shape),sha256=hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()) for k,v in fields.items()})

def get_bank(m,level):
    cm,cz,cd,ct,cb,cs,ids=q101.inputs();base=np.zeros(cm.n);base[ids]=cb[ids]
    with np.load(D/f'Q-53/mesh-{m.n}.npz') as raw:
        assert np.array_equal(raw['xyz'],m.xyz) and np.array_equal(raw['meshArea'],m.area)
        support=raw['validSupportFraction'].copy();coef=raw['coefficientPerExactCellArea'].copy()
    if level==2:
        assert np.array_equal(m.xyz,cm.xyz);return base,support,np.arange(m.n),ids
    parent=np.repeat(np.arange(cm.n),4);assert len(parent)==m.n
    childA=m.area.reshape(cm.n,4);assert np.max(abs(childA.sum(axis=1)-cm.area)/cm.area)<1e-13
    weights=(coef*m.area).reshape(cm.n,4);den=weights.sum(axis=1)
    if np.any((base>0)&(den<=0)):raise ValueError('unsupported fine children for active parent')
    weight=np.divide(weights,den[:,None],out=np.zeros_like(weights),where=den[:,None]>0)
    masses=(base*cm.area)[:,None]*weight;fine=(masses.ravel()/m.area)
    assert np.max(abs(masses.sum(axis=1)-base*cm.area))<.001 and np.all(fine[support==0]==0)
    return fine,support,parent,ids

def init(level=2,scenario='rest',seed=(.25,.55),eps=.006,omega=OMEGA,zoff=0.,datum=0.,terrain=True):
    if scenario not in ('rest','pulse','contrast','contrast_source_off','cold_cloud'):raise ValueError('known scenario')
    if len(seed)!=2 or not all(np.isfinite(x) and x>=0 for x in seed) or sum(seed)>1:raise ValueError('finite seed')
    m,z,dry,T,u=q84.setup(level,terrain=terrain,eps=eps if scenario in ('pulse','contrast','contrast_source_off','cold_cloud') else 0.,omega=omega)
    if level==3:
        # Matched mesh comparison: preserve BOTH coarse dry layer stocks, not
        # default Q84 max-relief-dependent fine layer split. Actual isothermal
        # hydrostatic constant interface obtained analytically at each mesh.
        cm,cz,cd,ct,cu=q84.setup(2,terrain=terrain);M=cm.area@cd;area=m.area.sum();Pi=G*M[1]/area;scale=R*T[0,0]/G
        zi=scale*np.log((M[0]*G/Pi+area)/(m.area@np.exp(-z/scale)))
        if zi<=max(z):raise ValueError('matched hydrostatic lower layer would be absent')
        dry=np.column_stack((Pi*np.expm1((zi-z)/scale)/G,np.full(m.n,Pi/G)))
        if scenario in ('pulse','contrast','contrast_source_off','cold_cloud'):
            f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2];dry[:,0]*=1+eps*f;dry[:,0]*=M[0]/(m.area@dry[:,0])
        assert np.max(abs(m.area@dry-M)/M)<1e-14
    z=z+zoff;bank,support,parent,ids=get_bank(m,level);p0=replace(p,href=datum)
    if scenario in ('rest','pulse'):bank*=0;seed=(0.,0.)
    if scenario=='contrast_source_off':seed=(0.,0.)
    if scenario in ('contrast','contrast_source_off','cold_cloud'):
        X,Y,Z=m.xyz.T;c,e,n=q84.basis(m)
        if scenario=='cold_cloud':T=np.column_stack((240.+30*X,210.+20*Y))
        else:T=np.column_stack((257.+35*X,245.+40*Y))
        u[:,0]=6.0*Z[:,None]*e+2.0*X[:,None]*n;u[:,1]=-9.0*Y[:,None]*e+3.0*X[:,None]*n
    W=bank[:,None]*np.asarray(seed)[None,:];s=dry+W;over=np.column_stack((s.sum(axis=1),s[:,1]));q=np.zeros((m.n,2,8));q[:,:,0]=s;q[:,:,1:4]=s[:,:,None]*u;q[:,:,5]=W
    for k,j in np.ndindex(2,2):
        # k = layer, j = ice/liquid branch; actual Q49 support.
        kind='ice' if j==0 else 'liquid';mask=T[:,k]<=th.TM if j==0 else T[:,k]>th.TM
        fac=over[mask,k]/s[mask,k];V=th.th.sat_v(T[mask,k],over[mask,k],W[mask,k]*fac,p0,kind)/fac;cond=W[mask,k]-V
        q[mask,k,6]=V;q[mask,k,7]=cond if kind=='liquid' else 0.;q[mask,k,4]=CP*dry[mask,k]*T[mask,k]+V*th.phase_enthalpy(T[mask,k],'vapour',p0)+cond*th.phase_enthalpy(T[mask,k],kind,p0)+.5*s[mask,k]*np.sum(u[mask,k]**2,axis=1)
    q,a=geometry(q,z,p0);ground=bank-W.sum(axis=1);assert np.max(abs(q[:,:,5].sum(axis=1)+ground-bank))<1e-12
    return q,z,m,p0,bank,ground,support,parent,ids

def snapshot(q,a,m,omega):
    return dict(q=q.copy(),T=a['T'].copy(),E=a['E'].copy(),Pi=a['Pi'].copy(),h=a['h'].copy(),J=q84.Jdensity(m,a['s'],a['u'],omega),species=constituent(q))

def archive_parts(name,fields,stage,meshSize):
    # group cumulative face fluxes and cell states; no single binary >800k
    base={k:v for k,v in fields.items() if not k.startswith('integral_')};flux={k:v for k,v in fields.items() if k.startswith('integral_')};out=[]
    out.append(write_npz(P/(name+'-cells.npz'),base))
    out.append(write_npz(P/(name+'-integrals.npz'),flux))
    for i,sp in enumerate(stage):
        # actual stage split: states + edge input, with identical step index
        st={k:v for k,v in sp.items() if k.startswith(('pre_','post_')) or k in ('stage','dt')};fl={k:v for k,v in sp.items() if k not in st or k in ('stage','dt')}
        out.append(write_npz(P/(name+f'-stage{i}-cells.npz'),st));out.append(write_npz(P/(name+f'-stage{i}-flux.npz'),fl))
    return out

def run(name,seconds=3600.,dt=100.,omega=OMEGA,work=True,compare_dry=False,**kw):
    if not np.isfinite(seconds+dt) or seconds<=0 or dt<=0:raise ValueError('finite duration')
    q,z,m,p0,bank,ground,support,parent,ids=init(omega=omega,**kw);q,a=geometry(q,z,p0);A=m.area;initial=snapshot(q,a,m,omega);u0=a['u'].copy();t=0.;I={};stats=[];stage=[];timing=0.;parity=np.zeros(4)
    if compare_dry:
        assert np.count_nonzero(q[:,:,5])==0;ds,dtT,du=a['s'].copy(),a['T'].copy(),a['u'].copy()
    nstep=int(math.ceil(seconds/dt));selected={0,nstep//2,nstep-1}
    faceKeys=('F','FE','Fspecies','FJP','FJA','St','Si');cellKeys=('work','phi','phase_delta');globalMaxDonor=np.zeros(5);maxr=np.zeros(12)
    E0=np.sum(A[:,None].astype(np.longdouble)*a['E'],dtype=np.longdouble);J0=np.sum(A[:,None].astype(np.longdouble)*initial['J'],axis=0,dtype=np.longdouble);stock0=np.sum(A[:,None,None].astype(np.longdouble)*initial['species'],axis=0,dtype=np.longdouble);normJ=float(sum(stock0[:,0]))*m.radius*400.;bankTotal=float(A@bank);waterNorm=max(1.,bankTotal);dryNorm=float(stock0[:,0].sum());tindex=0
    while t<seconds:
        h=min(dt,seconds-t);pre=snapshot(q,a,m,omega) if tindex in selected else None
        st=time.perf_counter();q,d=step(q,z,m,h,omega,work=work,p0=p0);timing+=time.perf_counter()-st
        q,a=geometry(q,z,p0);t+=h
        for k in faceKeys:I[k]=I.get(k,0)+h*d[k].astype(np.longdouble)
        for k in cellKeys:I[k]=I.get(k,0)+d[k].astype(np.longdouble)
        if compare_dry:
            ds,dtT,du,_=q84.step(ds,dtT,du,z,m,h,omega,work=work);parity=np.maximum(parity,[np.max(abs(a['s']-ds)),np.max(abs(a['T']-dtT)),np.max(abs(a['u']-du)),np.max(abs(a['E']-q84.geom(ds,dtT,du,z)['E']))])
        curr=snapshot(q,a,m,omega);stock=np.sum(A[:,None,None].astype(np.longdouble)*curr['species'],axis=0,dtype=np.longdouble);energy=np.sum(A[:,None].astype(np.longdouble)*a['E'],dtype=np.longdouble);J=np.sum(A[:,None].astype(np.longdouble)*curr['J'],axis=0,dtype=np.longdouble);torque=np.stack((I['St'].sum(axis=0),I['Si'].sum(axis=0)));phase=np.sum(A[:,None,None].astype(np.longdouble)*I['phase_delta'],axis=0,dtype=np.longdouble)
        energyRel=float(abs(energy-E0)/abs(E0));waterRel=float(abs((stock[:,1:]-stock0[:,1:]).sum())/waterNorm);dryRel=float(abs((stock[:,0]-stock0[:,0]).sum())/dryNorm);Jrel=float(np.max(abs(J-J0-torque.sum(axis=0)))/normJ);inertialRel=float(abs(energy-E0+omega*(sum(J-J0)-sum(torque[0])))/max(1.,abs(E0+omega*sum(J0))));phaseRel=float(np.max(abs(stock[:,1:]-stock0[:,1:]-phase[:,1:]))/waterNorm)
        maxr=np.maximum(maxr,[energyRel,waterRel,dryRel,Jrel,inertialRel,phaseRel,d['local_E'],d['local_J'],d['work_product'],d['species_representation'],d['supersatPa'],d['cloudSaturationRelative']]);globalMaxDonor=np.maximum(globalMaxDonor,d['donor'])
        assert max(energyRel,waterRel,dryRel,Jrel,inertialRel,phaseRel)<2e-11
        stats.append([t,h,energyRel,waterRel,dryRel,Jrel,inertialRel,phaseRel,d['local_E'],d['local_J'],d['work_product'],d['species_representation'],d['local_dry'],d['acoustic'],d['multi'],d['multiDonor'],np.max(d['iterations']),np.max(np.linalg.norm(a['u'],axis=2)),np.min(curr['species']),*(d['donor']),*np.asarray(stock[:,1:].ravel(),float),d['supersatPa'],d['cloudSaturationRelative']])
        if pre is not None:
            stage.append(dict(stage=tindex,dt=h,**{'pre_'+k:v for k,v in pre.items()},**{'post_'+k:v for k,v in curr.items()},**{k:d[k] for k in (*faceKeys,*cellKeys,'rawstock','rawconst','iterations','forces')}));
        tindex+=1
    final=snapshot(q,a,m,omega);stats=np.array(stats);torque=np.stack((I['St'].sum(axis=0),I['Si'].sum(axis=0)));workJ=float(A.astype(np.longdouble)@I['work']);phase=np.sum(A[:,None,None].astype(np.longdouble)*I['phase_delta'],axis=0,dtype=np.longdouble)
    rms=lambda u:np.sqrt(A@np.sum(u*u,axis=2)/sum(A)).tolist()
    areaStats=lambda ss:(A@ss).tolist()
    values=dict(name=name,cells=m.n,edges=len(m.l),seconds=seconds,dt=dt,omega=omega,work=work,config=kw,steps=tindex,sampledStages=[int(x['stage']) for x in stage],bankKg=bankTotal,bankCells=int(np.count_nonzero(bank)),initialWaterKg=areaStats(initial['species'][:,:,1:].sum(axis=-1)),finalWaterKg=areaStats(final['species'][:,:,1:].sum(axis=-1)),initialSpeciesKg=np.asarray(stock0,float).tolist(),finalSpeciesKg=np.asarray(stock,float).tolist(),netPhaseSpeciesKg=np.asarray(phase,float).tolist(),groundBankKg=float(A@ground),initialCloudCells=int(np.count_nonzero(initial['species'][:,:,2:])),finalCloudCells=int(np.count_nonzero(final['species'][:,:,2:])),initialWindRms=rms(u0),finalWindRms=rms(a['u']),windDriftRms=rms(a['u']-u0),maxWind=float(stats[:,17].max()),PiShiftPa=[float(np.min(final['Pi']-initial['Pi'])),float(np.max(final['Pi']-initial['Pi']))],hShiftM=[float(np.min(final['h']-initial['h'])),float(np.max(final['h']-initial['h']))],workJ=workJ,massPhiJ=float(A.astype(np.longdouble)@I['phi']),terrainTorque=np.asarray(torque[0],float).tolist(),interfaceTorque=np.asarray(torque[1],float).tolist(),angularChange=np.asarray(J-J0,float).tolist(),
        maxDonor=globalMaxDonor.tolist(),maxActiveMultiCells=int(stats[:,14].max()),maxMultipleOutgoingCells=int(stats[:,15].max()),maxAcoustic=float(stats[:,13].max()),maxIterations=int(stats[:,16].max()),residuals=dict(zip(('rotatingEnergy','water','dry','axial','inertial','phase','localE','localJ','product','representation','supersatPa','cloudSaturationRelative'),maxr.tolist())),dryParity=dict(zip(('s','T','u','E'),parity.tolist())) if compare_dry else None,stepCpuSeconds=timing)
    if compare_dry:assert max(parity[:3])<1e-8 and parity[-1]<1e-4
    fields=dict(**{'initial_'+k:v for k,v in initial.items()},**{'final_'+k:v for k,v in final.items()},**{'integral_'+k:np.asarray(v,float) for k,v in I.items()},area=A,xyz=m.xyz,z=z,bank=bank,ground=ground,support=support,parent=parent,selectedBankParents=ids,stats=stats)
    return values,fields,stage

def main():
    cfg=[('rest320',dict(scenario='rest',compare_dry=True)),('pulse320',dict(scenario='pulse',compare_dry=True)),('source_off',dict(scenario='contrast_source_off',compare_dry=True)),('wet320',dict(scenario='contrast')),('wet320_dt50',dict(scenario='contrast',dt=50.)),('wet1280',dict(scenario='contrast',level=3,dt=50.)),('cold_cloud',dict(scenario='cold_cloud',seconds=1800.))]
    results=[];archive={}
    for name,opts in cfg:
        a,fields,stage=run(name,**opts);archive[name]=archive_parts(name,fields,stage,a['cells']);results.append(a)
        print(name,{k:a[k] for k in ('initialSpeciesKg','finalSpeciesKg','netPhaseSpeciesKg','bankKg','maxWind','maxMultipleOutgoingCells','PiShiftPa','hShiftM','maxIterations','residuals','dryParity','stepCpuSeconds')},flush=True)
    inputs=[D/'Q-102/model.py',D/'Q-101/model.py',D/'Q-84/experiment.py',D/'Q-78/experiment.py',D/'Q-73/experiment.py',D/'Q-66/sphere/core.py',D/'Q-49/sphere/core.py',D/'Q-49/sphere/thermo.py',D/'Q-45/thermo/thermo.py',D/'Q-62/column.py',D/'Q-55/column.py',D/'Q-53/mesh-320.npz',D/'Q-53/mesh-1280.npz',D/'Q-59/terrain-320.npz',D/'Q-59/terrain-1280.npz',P/'model.py',P/'experiment.py']
    # Timing is measured but not part of deterministic array content.
    (P/'results.json').write_text(json.dumps(dict(scope='Q102 all simultaneous real faces, shared two-layer moist horizontal operator only; no IX',cases=results,archive=archive,sourceSHA={str(v.relative_to(D)):sha(v) for v in inputs}),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
