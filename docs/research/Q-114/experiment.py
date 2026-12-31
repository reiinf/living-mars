"""Actual integrated finite common atmosphere cases, no live canonical changes."""
from model import *
q108exp=load('q114_q108exp',D/'Q-108/experiment.py')
sha=q108exp.sha;write_npz=q108exp.write_npz

def init(scenario='cold_seed',eps=.003,velocity=True,seed=None,omega=OMEGA,zoff=0.,datum=0.):
    if scenario not in ('dry','dry_heat','source_off','warm','cold_unseeded','cold_seed','cold_surface'):raise ValueError('known scenario')
    m,z,dry,T,u=q84.setup(eps=eps,omega=omega);bank,support,parent,ids=q108exp.get_bank(m,2);z=z+zoff;p0=replace(p,href=datum)
    if scenario in ('dry','dry_heat'):bank*=0
    if scenario in ('cold_seed','cold_unseeded','source_off'):T[:,1]=210.
    if scenario=='cold_surface':T[:]=[205.,195.]
    if seed is None:seed=(0.,.5) if scenario=='cold_seed' else (.3,.4) if scenario=='cold_surface' else (0.,0.)
    if len(seed)!=2 or not all(np.isfinite(v) and v>=0 for v in seed) or sum(seed)>1:raise ValueError('finite source split')
    if velocity:
        c,e,n=q84.basis(m);X,Y,Z=m.xyz.T;u[:,0]=.6*Z[:,None]*e+.2*X[:,None]*n;u[:,1]=-.9*Y[:,None]*e+.3*X[:,None]*n
    W=bank[:,None]*np.asarray(seed)[None,:];sig=dry+W;over=np.column_stack((sig.sum(axis=1),sig[:,1]));q=np.zeros((m.n,2,8));q[:,:,0]=sig;q[:,:,1:4]=sig[:,:,None]*u;q[:,:,5]=W
    for j in range(2):
        for kind,mask in [('ice',T[:,j]<=th.TM),('liquid',T[:,j]>th.TM)]:
            fac=over[mask,j]/sig[mask,j];V=th.th.sat_v(T[mask,j],over[mask,j],W[mask,j]*fac,p0,kind)/fac;cond=W[mask,j]-V
            q[mask,j,6]=V;q[mask,j,7]=cond if kind=='liquid' else 0.
            q[mask,j,4]=CP*dry[mask,j]*T[mask,j]+V*th.phase_enthalpy(T[mask,j],'vapour',p0)+cond*th.phase_enthalpy(T[mask,j],kind,p0)+.5*sig[mask,j]*np.sum(u[mask,j]**2,axis=1)
    q,_=q108.geometry(q,z,p0);s=ground.surface_state(bank-W.sum(axis=1),T[:,0],T[:,0],m,p0,CS,CD)
    assert np.max(abs(q[:,:,5].sum(axis=1)+s[:,0]-bank))<1e-12
    return q,s,z,m,p0,bank,support,ids

def snap(q,s,z,m,omega,p0):
    q,a,B,J,Jg=book(q,s,z,m,omega,p0)
    return dict(q=q,s=s.copy(),T=a['T'],E=a['E'],h=a['h'],Pi=a['Pi'],J=J,groundJ=Jg,book=B,species=q108.constituent(q))

def archive(name,fields,stages):
    # Each complete cumulative and representative stage fits below 800KB;
    # one file per stage instead of several tiny packs.
    out=[write_npz(P/(name+'-cumulative.npz'),fields)]
    for j,st in enumerate(stages):out.append(write_npz(P/(name+f'-stage{j}.npz'),st))
    return out

def run(name,seconds=1200.,dt=100.,omega=OMEGA,scenario='cold_seed',eps=.003,velocity=True,seed=None,K=1000.,r=3e-6,k=3e-7,radiation=True,fall=True,settle=True,horizontal=True,compare='none',zoff=0.,datum=0.):
    q,s,z,m,p0,bank,support,ids=init(scenario,eps,velocity,seed,omega,zoff,datum);A=m.area;initial=snap(q,s,z,m,omega,p0);u0=q[:,:,1:4]/q[:,:,0,None];B0=np.sum(A[:,None].astype(np.longdouble)*initial['book'],axis=0,dtype=np.longdouble)
    denom=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),max(1.,abs(B0[0])*m.radius*400.)],np.longdouble)
    records=q101.q83.forcing(seconds,dt);selected={0,len(records)-1};I={};stages=[];stats=[];maxr=np.zeros(5);maxLocal=np.zeros(4);maxHorizontal=np.zeros(6);maxDonor=np.zeros(5);timeStep=0.;parity=np.zeros(4);compq=q.copy();comps=s.copy()
    if compare=='Q95':
        assert not np.any(q[:,:,5]) and K==k==0 and not fall and not settle and radiation and horizontal
        ds=q[:,:,0].copy();dT=initial['T'].copy();du=u0.copy();dTs,dTd,_=ground.surface_decode(s,p0,CS,CD)
    if compare=='Q108':assert K==k==0 and not fall and not settle and not radiation and horizontal
    rateMin=np.full(2,np.inf);rateMax=np.zeros(2);prange=[np.inf,-np.inf];peakMomentum=0.
    for j,rec in enumerate(records):
        before=snap(q,s,z,m,omega,p0) if j in selected else None
        st=time.perf_counter();q,s,led,d=step(q,s,z,m,rec,omega,K=K,r=r,k=k,radiation=radiation,fall=fall,settle=settle,horizontal=horizontal,p0=p0);timeStep+=time.perf_counter()-st
        now=snap(q,s,z,m,omega,p0);h=rec[0]
        if compare=='Q108':
            compq,_=q108.step(compq,z,m,h,omega,p0=p0);parity=np.maximum(parity,[np.max(abs(q-compq)),np.max(abs(s-comps)),0.,0.]);assert np.array_equal(q,compq) and np.array_equal(s,comps)
        if compare=='Q95':
            dT,dTs,dTd,_,_=q95.heat(ds,dT,du,z,dTs,dTd,m,rec,True);ds,dT,du,_=q84.step(ds,dT,du,z,m,h,omega);Ts,Td,_=ground.surface_decode(s,p0,CS,CD);parity=np.maximum(parity,[np.max(abs(q[:,:,0]-ds)),np.max(abs(now['T']-dT)),np.max(abs(q[:,:,1:4]/q[:,:,0,None]-du)),max(np.max(abs(Ts-dTs)),np.max(abs(Td-dTd)))])
            assert np.max(parity)<1e-8
        # Cumulative exact flux/transfer ledger. Rates, instantaneous residuals
        # and pressure fields are diagnostic; not accumulated as transferred amounts.
        for key,val in led.items():
            if key in ('fallRate','fallV','fallKn','fallRe','settleRate','settleV','settleKn','settleRe','spectralPressure','mixConductance','mixRelax','mixGeometry','groundActive') or key.endswith(('_error','_product')):continue
            v=np.asarray(val,np.longdouble)
            if key in ('h_F','h_FE','h_Fspecies','h_FJP','h_FJA','h_St','h_Si'):v=v*h
            I[key]=I.get(key,0)+v
        for irate,rname in enumerate(('fallRate','settleRate')):
            rate=led[rname];mask=rate>0
            if np.any(mask):rateMin[irate]=min(rateMin[irate],float(rate[mask].min()));rateMax[irate]=max(rateMax[irate],float(rate[mask].max()))
        if radiation:prange=[min(prange[0],float(np.min(led['spectralPressure']))),max(prange[1],float(np.max(led['spectralPressure'])))];
        peakMomentum=max(peakMomentum,float(np.max(np.linalg.norm(led['fallPacket'][:,1:4],axis=1))),float(np.max(np.linalg.norm(led['mixPacket'][:,1:4],axis=1))),float(np.max(np.linalg.norm(led['groundMomentum'],axis=1))))
        B=np.sum(A[:,None].astype(np.longdouble)*now['book'],axis=0,dtype=np.longdouble);dB=B-B0;toa=A.astype(np.longdouble)@(I['ASR']-I['OLR']);terrain=I['h_St'].sum(dtype=np.longdouble);dB[2]-=toa;dB[3]-=terrain
        err=np.asarray(abs(dB)/denom,float);inertial=float(abs(dB[2]+omega*dB[3])/max(1.,abs(B0[2]+omega*B0[3])));maxr=np.maximum(maxr,np.r_[err,inertial]);assert max(maxr)<2e-11
        maxLocal=np.maximum(maxLocal,d['localResidual']);maxHorizontal=np.maximum(maxHorizontal,d['horizontalResidual']);maxDonor=np.maximum(maxDonor,d['maxDonor']);X=now['species'];stock=np.sum(A[:,None,None].astype(np.longdouble)*X,axis=0,dtype=np.longdouble)
        stats.append([j,h,rec[1],*err,inertial,*d['localResidual'],*d['horizontalResidual'],*d['maxDonor'],d['maxAcoustic'],d['multi'],float(np.max(np.linalg.norm(q[:,:,1:4]/q[:,:,0,None],axis=2))),float(np.min(X)),float(A@s[:,0]),float(A@led['fallMass']),float(A@led['ice_settled']),float(A@led['evaporated']),float(A@led['deposited']),float(np.count_nonzero(led['groundActive'])),float(np.count_nonzero(X[:,:,2:])),*np.array(stock[:,1:].ravel(),float)])
        if before is not None:stages.append(dict(index=j,record=rec,qlocal=d['qlocal'],**{'pre_'+k:v for k,v in before.items()},**{'post_'+k:v for k,v in now.items()},**led))
    final=snap(q,s,z,m,omega,p0);rms=lambda v:np.sqrt(A@np.sum(v*v,axis=2)/sum(A)).tolist();weighted=lambda x:np.asarray(np.tensordot(A.astype(np.longdouble),x,axes=(0,0)),float).tolist()
    rateMin=np.where(np.isfinite(rateMin),rateMin,0.);prange=prange if radiation else [0.,0.]
    out=dict(name=name,cells=m.n,seconds=seconds,dt=dt,omega=omega,steps=len(records),config=dict(scenario=scenario,eps=eps,velocity=velocity,seed=seed,K=K,r=r,k=k,radiation=radiation,fall=fall,settle=settle,horizontal=horizontal,zoff=zoff,datum=datum),compare=compare,bankKg=float(A@bank),initialSpeciesKg=weighted(initial['species']),finalSpeciesKg=weighted(final['species']),initialSurfaceWaterKg=float(A@initial['s'][:,0]),finalSurfaceWaterKg=float(A@final['s'][:,0]),
        finalWindRms=rms(final['q'][:,:,1:4]/final['q'][:,:,0,None]),windDriftRms=rms(final['q'][:,:,1:4]/final['q'][:,:,0,None]-u0),maxWind=float(np.array(stats)[:,25].max()),PiShift=[float(np.min(final['Pi']-initial['Pi'])),float(np.max(final['Pi']-initial['Pi']))],hShift=[float(np.min(final['h']-initial['h'])),float(np.max(final['h']-initial['h']))],surfaceTemperatureRange=[float(np.min(ground.surface_decode(final['s'],p0,CS,CD)[0])),float(np.max(ground.surface_decode(final['s'],p0,CS,CD)[0]))],
        initialCloudLayerCells=int(np.count_nonzero(initial['species'][:,:,2:])),finalCloudLayerCells=int(np.count_nonzero(final['species'][:,:,2:])),maxCloudLayerCells=int(np.array(stats)[:,33].max()),positiveFallSettleRateMin=rateMin.tolist(),positiveFallSettleRateMax=rateMax.tolist(),opacityMidpointMbar=prange,peakMomentumPacketKgMperM2S=peakMomentum,maxMultipleHorizontalOutgoingCells=int(np.array(stats)[:,24].max()),maxDonor=maxDonor.tolist(),maxLocalResidual=maxLocal.tolist(),maxHorizontalResidual=maxHorizontal.tolist(),maxGlobalResidual=dict(zip(('dry','water','rotatingEnergy','axial','inertial'),maxr.tolist())),parity=parity.tolist(),stepWallSeconds=timeStep,flows={k:weighted(v) for k,v in I.items() if v.shape[0]==m.n and not k.endswith('_dq') and not k.endswith('_dE') and not k.endswith('_dJ') and k!='h_phase_delta'},angularTerrain=float(I['h_St'].sum(dtype=np.longdouble)),angularInterfacePair=float(I['h_Si'].sum(dtype=np.longdouble)),globalInitialBook=np.asarray(B0,float).tolist(),globalFinalBook=np.asarray(B,float).tolist())
    if scenario=='source_off':assert np.count_nonzero(q[:,:,5:])==0 and np.array_equal(s[:,0],initial['s'][:,0])
    fields=dict(**{'initial_'+k:v for k,v in initial.items()},**{'final_'+k:v for k,v in final.items()},**{'I_'+k:np.asarray(v,float) for k,v in I.items()},area=A,xyz=m.xyz,z=z,bank=bank,support=support,ids=ids,stats=np.array(stats))
    return out,fields,stages

def main():
    cfg=[('dry_off',dict(scenario='dry',seconds=600.,K=0.,k=0.,radiation=False,fall=False,settle=False,compare='Q108')),
         ('dry_heat',dict(scenario='dry_heat',seconds=600.,eps=0.,velocity=False,K=0.,k=0.,fall=False,settle=False,compare='Q95')),
         ('source_off',dict(scenario='source_off',seconds=600.,k=0.)),
         ('warm',dict(scenario='warm')),
         ('cold_unseeded',dict(scenario='cold_unseeded')),
         ('cold_seed',dict(scenario='cold_seed')),
         ('cold_seed_halfdt',dict(scenario='cold_seed',dt=50.)),
         ('cold_seed_no_fall',dict(scenario='cold_seed',fall=False,settle=False)),
         ('cold_surface',dict(scenario='cold_surface',seconds=600.))]
    results=[];packs={}
    for name,opts in cfg:
        result,fields,stages=run(name,**opts);packs[name]=archive(name,fields,stages);results.append(result)
        print(name,{k:result[k] for k in ('finalSpeciesKg','finalSurfaceWaterKg','finalWindRms','maxGlobalResidual','maxLocalResidual','parity','peakMomentumPacketKgMperM2S','stepWallSeconds')},'fall',result['flows']['fallMass'],'settle',result['flows']['ice_settled'],'evap',result['flows']['evaporated'],'dep',result['flows']['deposited'],flush=True)
        (P/'partial.json').write_text(json.dumps(dict(cases=results,archive=packs),indent=2,allow_nan=False))
    src=[D/'Q-108/model.py',D/'Q-108/experiment.py',D/'Q-107/model.py',D/'Q-101/model.py',D/'Q-95/model.py',D/'Q-89/model.py',D/'Q-84/experiment.py',D/'Q-62/column.py',D/'Q-55/column.py',D/'Q-45/warm-column/model.py',D/'Q-49/sphere/thermo.py',D/'Q-53/mesh-320.npz',D/'Q-59/terrain-320.npz',P/'model.py',P/'experiment.py']
    (P/'results.json').write_text(json.dumps(dict(scope='Q108 + Q107 finite moving vertical/ground momentum and Q101/Q95 heat, 320 actual MOLA; research only',cases=results,archive=packs,sourceSHA={str(v.relative_to(D)):sha(v) for v in src}),indent=2,allow_nan=False));(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
