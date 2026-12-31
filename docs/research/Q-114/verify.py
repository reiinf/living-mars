"""Independent endpoint/cumulative ledger and sampled local-operator/actual Q107 parity.
Horizontal full-step reuse checks handoff; algebraic conservation checks independent.
"""
from model import *
from experiment import run,init,write_npz,sha

checks=0;maxima={};scalarChecks=0
def check(name,a,b,*,atol=0.,scale=None,rtol=0.):
    global checks
    a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)));denom=float(scale if scale is not None else max(1.,np.max(abs(b))))
    maxima[name]=max(err/denom if rtol else err,maxima.get(name,0.));checks+=int(max(a.size,b.size))
    if err>atol+rtol*denom:raise AssertionError((name,err,atol,rtol,denom))

def div(n,l,r,F):
    out=np.zeros((n,)+F.shape[1:],dtype=np.longdouble);np.add.at(out,l,-F);np.add.at(out,r,F);return out

def same_source(n,l,r,F):
    out=np.zeros((n,)+F.shape[1:],dtype=np.longdouble);np.add.at(out,l,.5*F);np.add.at(out,r,.5*F);return out

def species(q):
    return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],(q[:,:,5]-q[:,:,6])-q[:,:,7],q[:,:,7]),axis=-1)

def endpoint(q,s,T,z,m,omega):
    sig=q[:,:,0];w=q[:,:,5];v=q[:,:,6];L=q[:,:,7];I=(w-v)-L;D=sig-w;u=q[:,:,1:4]/sig[:,:,None];K=.5*np.sum(q[:,:,1:4]**2,axis=-1)/sig
    H=CP*D*T+v*th.phase_enthalpy(T,'vapour',p)
    for C,kind in [(np.maximum(I,0.),'ice'),(L,'liquid')]:
        mask=C>1e-13
        if np.any(mask):H[mask]+=C[mask]*th.phase_enthalpy(T[mask],kind,p)
    check('caloric',H+K,q[:,:,4],atol=2e-5)
    Pb=G*sig.sum(axis=1);Pi=G*sig[:,1];A=(R*D+p.Rv*v)*T;h=A[:,0]*np.log(Pb/Pi)/(G*sig[:,0]);E=H+K+G*z[:,None]*sig+np.column_stack((-Pi*h,Pi*h));J=m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2]+omega*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)[:,None]*sig;jg=omega*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*s[:,0]+s[:,3]
    partial=np.column_stack((Pb,Pi))*p.Rv*v/(R*D+p.Rv*v);es=np.empty_like(T)
    for kind,mask in [('ice',T<=th.TM),('liquid',T>th.TM)]:
        if np.any(mask):es[mask]=th.psat(T[mask],kind)
    check('supersaturation',np.maximum(partial-es,0.),0.,atol=1e-8);cloud=I+L>1e-9
    if np.any(cloud):check('cloud_eq',partial[cloud]/es[cloud],1.,atol=1e-8)
    assert np.min(D)>0 and np.min(w)>=0 and np.min(I)>=-1e-12 and np.min(v)>=0 and np.min(L)>=0
    B=np.column_stack((D.sum(axis=1),w.sum(axis=1)+s[:,0],E.sum(axis=1)+s[:,1]+s[:,2]+G*z*s[:,0],J.sum(axis=1)+jg))
    return dict(E=E,J=J,groundJ=jg,book=B,h=h,Pi=Pi,A=A,Pb=Pb,T=T,u=u,stock=species(q),sig=sig)

def cumulative(f,I,m,case):
    A=m.area;z=f['z'];q0=f['initial_q'];q1=f['final_q'];s0=f['initial_s'];s1=f['final_s'];om=case['omega'];l,r=m.l,m.r;n=m.n
    a=endpoint(q0,s0,f['initial_T'],z,m,om);b=endpoint(q1,s1,f['final_T'],z,m,om)
    for k in ('E','J','h','Pi','groundJ','book'):
        tol=.01 if k in ('J','groundJ','book') else 2e-5 if k=='E' else 1e-8
        check('endpoint_'+k,a[k],f['initial_'+k],atol=tol);check('endpoint_'+k,b[k],f['final_'+k],atol=tol)
    localdq=sum(I['I_'+k+'_dq'] for k in ('mix','fall','rad','ground'));localstock=species(localdq)
    expS=a['stock']+localstock+div(n,l,r,I['I_h_Fspecies'])/A[:,None,None]+I['I_h_phase_delta'];check('cumulative_DVIL',expS,b['stock'],atol=3e-8)
    expMass=q0[:,:,0]+localdq[:,:,0]+div(n,l,r,I['I_h_F'])/A[:,None];check('cumulative_mass',expMass,q1[:,:,0],atol=3e-8)
    W=I['I_h_work'];localE=sum(I['I_'+k+'_dE'] for k in ('mix','fall','rad','ground'));expE=a['E']+localE+div(n,l,r,I['I_h_FE'])/A[:,None]+np.column_stack((-W,W));check('cumulative_layerE',expE,b['E'],atol=3e-4)
    localJ=sum(I['I_'+k+'_dJ'] for k in ('mix','fall','rad','ground'));expJ=a['J']+localJ+(div(n,l,r,I['I_h_FJP']+I['I_h_FJA'])+same_source(n,l,r,I['I_h_St']+I['I_h_Si']))/A[:,None];check('cumulative_layerJ',expJ,b['J'],rtol=1e-11,scale=np.max(a['sig'])*m.radius*400)
    localprod=sum(I['I_'+k+'_work']+I['I_'+k+'_phi'] for k in ('mix','fall','rad','ground'));check('pressure_product_total',b['Pi']*b['h']-a['Pi']*a['h'],localprod+W+I['I_h_phi'],atol=3e-6)
    gmass=I['I_ice_settled']+I['I_liquid_settled']+I['I_grant'];gheat=I['I_condensate_energy']+I['I_vapour_energy'];check('surface_mass',s1[:,0]-s0[:,0],gmass,atol=1e-10);check('surface_energy',s1[:,1]-s0[:,1],I['I_surfaceHeat']+gheat,atol=2e-6);check('deep_energy',s1[:,2]-s0[:,2],I['I_deepHeat'],atol=2e-6);check('surface_relJ',s1[:,3]-s0[:,3],I['I_groundAngular'],atol=1e-8);check('surface_momentum_torque',I['I_groundAngular'],m.radius*np.cross(m.xyz,I['I_groundMomentum'])[:,2],atol=3e-5)
    check('internal_vertical_mom',I['I_mix_dq'][:,:,1:4].sum(axis=1)+I['I_fall_dq'][:,:,1:4].sum(axis=1),0.,atol=1e-9);check('ground_momentum',I['I_ground_dq'][:,:,1:4].sum(axis=1),-I['I_groundMomentum'],atol=1e-9)
    check('initial_finite_bank',q0[:,:,5].sum(axis=1)+s0[:,0],f['bank'],atol=1e-12)
    # Full air+surface closed-book, not per-layer dry assumption after mixing.
    raw=A.astype(np.longdouble)@(b['book']-a['book']).astype(np.longdouble);expect=np.array([0.,0.,A.astype(np.longdouble)@(I['I_ASR']-I['I_OLR']),I['I_h_St'].sum(dtype=np.longdouble)],np.longdouble);norm=np.maximum(1.,abs(A.astype(np.longdouble)@a['book']))
    rel=np.max(abs(raw-expect)/norm);check('global_independent',rel,0.,atol=2e-11)
    if case['name']=='source_off':assert np.count_nonzero(q1[:,:,5:])==0 and np.array_equal(s0[:,0],s1[:,0])


def scalarprops(qrow,z,omega,xyz,radius):
    # Direct actual prior scalar Q55 pressure adapter; no Q114 geometry routine.
    q,T=col.q55.project(qrow,p);sig=q[:,0];D=sig-q[:,5];A=(R*D+p.Rv*q[:,6])*T;Pb=G*sig.sum();Pi=G*sig[1];h=A[0]*np.log(Pb/Pi)/(G*sig[0]);scale=A/(G*sig);u=q[:,1:4]/sig[:,None]
    return q,T,sig,Pb,Pi,h,scale,u

def replay(f,local,H,m,case,z):
    global scalarChecks
    cfg=case['config'];dt=float(f['record'][0]);rec=f['record'];q=f['pre_q'];s=f['pre_s'];n=m.n;omega=case['omega']
    mix=q+local['mix_dq'];fallq=mix+local['fall_dq'];rad=fallq+local['rad_dq'];gr=rad+local['ground_dq']
    # All local conserved H+KE, m, D/W changes directly from packet book.
    packet=local['mixPacket'];sign=np.array([-1.,1.])[None,:,None];check('mix_q8_packet',local['mix_dq'][:,:,:6],sign*packet[:,None,:6],atol=2e-6)
    packet=local['fallPacket'];check('fall_q8_packet',local['fall_dq'][:,:,:6],-sign*packet[:,None,:6],atol=2e-6)
    check('rad_q8_nomass_mom',local['rad_dq'][:,:,:4],0.,atol=1e-12);check('rad_heat',local['rad_dq'][:,:,4],local['layerHeat'],atol=2e-7)
    check('rad_TOA',local['layerHeat'].sum(axis=1)+local['surfaceHeat']+local['deepHeat'],local['ASR']-local['OLR'],atol=1e-7)
    check('handoff_q',gr,f['qlocal'],atol=2e-7)
    # Ground actual temperatures after finite heat; cumulative s state computed
    # independently from Q45 returned energy/grant/momentum ledger.
    sr=s.copy();sr[:,1]+=local['surfaceHeat'];sr[:,2]+=local['deepHeat'];sg=sr.copy();sg[:,0]+=local['ice_settled']+local['liquid_settled']+local['grant'];sg[:,1]+=local['condensate_energy']+local['vapour_energy'];sg[:,3]+=local['groundAngular'];check('stage_surface',sg,f['post_s'],atol=2e-7)
    # Independently calculate frozen geometry coefficients, actual Q107 drag and
    # parcel laws, exact Q101/Q95 radiation and Q45 ground on predeclared cells.
    active=np.flatnonzero(local['groundActive']>0);wet=np.flatnonzero(q[:,:,5].sum(axis=1)>0);fmax=int(np.argmax(local['fallMass']));smax=int(np.argmax(local['ice_settled']));gmax=int(np.argmax(abs(local['grant'])));ids=np.unique(np.r_[fmax,smax,gmax,active[:4],wet[:4],np.random.default_rng(114+int(f['index'])).choice(n,4,False)])
    solar=q101.q83.sun(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
    for i in ids:
        scalarChecks+=1;qi,T,sig,Pb,Pi,h,scale,u=scalarprops(q[i],z[i],omega,m.xyz[i],m.radius)
        cf=1/((h-scale[0]*(1-Pi/(Pb-Pi)*np.log(Pb/Pi)))/(Pi/(G*scale[0]))+scale[1]/(Pi/(G*scale[1])));cond=cfg['K']*cf;finit=sig[0]*sig[1]/sum(sig)*(-math.expm1(-cond*(1/sig[0]+1/sig[1])*dt));check('Q107_mix_factor',cf,local['mixGeometry'][i],atol=1e-15);check('Q107_mix_mass',finit,local['mixMass'][i],atol=1e-10)
        expected=qi[0]*(finit/sig[0])-qi[1]*(finit/sig[1]);expected[0]=0.;check('mix_momentum_energy',expected,local['mixPacket'][i],atol=1e-7)
        mi,Ti,si,Pbi,Pii,hi,scalei,ui=scalarprops(mix[i],z[i],omega,m.xyz[i],m.radius);ice=max(0.,mi[1,5]-mi[1,6]-mi[1,7]);rate=0.;ff=0.
        if cfg['fall'] and ice>0:
            drag=q107.drag(float(Ti[1]),float(Pii),cfg['r']);rate=drag['v']/scalei[1];ff=ice*(-math.expm1(-rate*dt));check('Q107_fall_speed',drag['v'],local['fallV'][i],atol=1e-13)
        check('Q107_fall_mass',ff,local['fallMass'][i],atol=1e-12);check('Q107_fall_rate',rate,local['fallRate'][i],atol=1e-14);check('fall_packet_momentum',ff*ui[1],local['fallPacket'][i,1:4],atol=1e-13)
        if ff:check('fall_packet_HKE',ff*(th.phase_enthalpy(Ti[1],'ice',p)+.5*np.dot(ui[1],ui[1])),local['fallPacket'][i,4],atol=1e-7)
        # Actual source Q101 radiation at same H without changing horizontal m;
        # source uses T/surface/finite water and no cloud optical addition.
        fi,Ti,si,Pbi,Pii,hi,scalei,ui=scalarprops(fallq[i],z[i],omega,m.xyz[i],m.radius);Ts,Td,_=ground.surface_decode(s[i:i+1],p,CS,CD)
        if cfg['radiation']:
            sf,af,olr,pr=q101.moist_lw(float(Ts[0]),Ti,fi);ASR=(1-alb[i])*solar[i];frac=(fi[:,0]-fi[:,5]);frac/=sum(frac);Hh=q95.SENS*(Ts[0]-Ti[0]);C=q95.COND*(Ts[0]-Td[0]);F=dt*(.08*ASR*frac+af);F[0]+=dt*Hh;Fs=dt*(.92*ASR+sf-Hh-C);Fd=dt*C
            check('Q101_heat_layers',F,local['layerHeat'][i],atol=1e-7);check('Q101_heat_ground',[Fs,Fd,dt*ASR,dt*olr],[local[k][i] for k in ('surfaceHeat','deepHeat','ASR','OLR')],atol=1e-7);check('Q101_optical_midpoint',pr,local['spectralPressure'][i],atol=1e-10)
        # Q45 actual ground movement with actual cell radius/overburden.
        ri,Ti,si,Pbi,Pii,hi,scalei,ui=scalarprops(rad[i],z[i],omega,m.xyz[i],m.radius);ice=max(0.,ri[0,5]-ri[0,6]-ri[0,7]);rate=0.
        if cfg['settle'] and ice>0:rate=q107.drag(float(Ti[0]),float(Pbi),cfg['r'])['v']*Pbi/(G*scalei[0]*si[0])
        check('Q107_settle_rate',rate,local['settleRate'][i],atol=1e-14)
        if local['groundActive'][i]:
            pp=col.q55.layer_params(ri,p)[0];mm=SimpleNamespace(n=1,xyz=m.xyz[i:i+1],area=m.area[i:i+1],radius=m.radius);qo,so,flow=ground.exchange(ri[:1],sr[i:i+1],mm,pp,dt,CS,CD,cfg['k'],rate);expected=ri.copy();expected[0]=qo[0];expected,_=col.q55.project(expected,p)
            check('actual_Q45_move_q',expected,gr[i],atol=2e-6);check('actual_Q45_move_s',so[0],sg[i],atol=2e-6)
            for k in ('ice_settled','deposited','evaporated','grant','condensate_energy','vapour_energy'):check('actual_Q45_'+k,flow[k][0],local[k][i],atol=1e-7)
    # Actual horizontal step on exact archived post-local state; check no reset
    # of mass, phase or momentum before passing to the previously audited Q108.
    if cfg['horizontal']:
        out,d=q108.step(f['qlocal'],z,m,dt,omega);check('actual_Q108_handoff_state',out,f['post_q'],atol=0.)
        for k in ('F','FE','Fspecies','FJP','FJA','St','Si','work','phi','phase_delta'):check('actual_Q108_'+k,d[k],H['h_'+k],atol=0.)
    else:check('no_horizontal',f['qlocal'],f['post_q'],atol=0.)


def zero_momentum_Q107():
    q,s,z,m,p0,bank,support,ids=init(scenario='cold_seed',eps=0.,velocity=False);rec=q101.q83.forcing(100.,100.)[0]
    qo,so,led,d=step(q,s,z,m,rec,K=1000.,r=3e-6,horizontal=False);solar=q101.q83.sun(m,rec);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
    for i in ids:
        a,b,F,res,err=q107.physical_step(q[i],s[i:i+1],z[i],100.,solar[i],alb[i],1000.,3e-6)
        check('Q107_static_q',a,qo[i],atol=2e-6);check('Q107_static_s',b[0],so[i],atol=2e-6)
        for a,b in [('swap','mixMass'),('ice_fall','fallMass'),('ASR','ASR'),('OLR','OLR'),('evaporated','evaporated'),('deposited','deposited'),('ice_settled','ice_settled')]:check('Q107_static_'+a,F[a],led[b][i],atol=2e-7)
    return len(ids)

def main():
    r=json.loads((P/'results.json').read_text());archive=r['archive'];arrcount=0
    for source,h in r['sourceSHA'].items():assert sha(D/source)==h
    m,z,dry,T,bank,support,ids=q101.inputs();base=np.zeros(m.n);base[ids]=bank[ids]
    for case in r['cases']:
        name=case['name'];packs={}
        for meta in archive[name]:
            path=P/meta['name'];assert path.stat().st_size==meta['size'] and sha(path)==meta['sha256'];f=np.load(path,allow_pickle=False);assert set(f.files)==set(meta['arrays']);arrcount+=len(f.files)
            for k,mm in meta['arrays'].items():assert list(f[k].shape)==mm['shape'] and hashlib.sha256(f[k].tobytes()).hexdigest()==mm['sha256']
            packs[meta['name']]=f
        cells=packs[name+'-cumulative.npz'];I=cells
        check('actual_grid',cells['xyz'],m.xyz);check('actual_area',cells['area'],m.area);check('actual_MOLA',cells['z'],z);check('actual_Q101_bank',cells['bank'],np.zeros(m.n) if name.startswith('dry_') else base);check('actual_Q101_support',cells['support'],support)
        cumulative(cells,I,m,case)
        for j in range(2):
            st=packs[name+f'-stage{j}.npz'];replay(st,st,st,m,case,z)
        print('checked',name,flush=True)
    staticN=zero_momentum_Q107()
    # Independent negative rotation, nondivisible three intervals, different
    # finite source split, K/r and initial pressure perturbation. Same shared state.
    cfg=dict(scenario='cold_surface',seconds=173.,dt=67.,omega=-5.4e-5,seed=(.13,.37),eps=-.0037,K=321.5,r=2.2e-6)
    held,fields,stages=run('independent_heldout',**cfg);datum,delta,_=run('datum',**cfg,zoff=100000.,datum=42000.);errs={}
    for k in ('final_T','final_h','final_species','final_Pi'):
        errs[k]=float(np.max(abs(fields[k]-delta[k])));assert errs[k]<2e-6
    uq=lambda f:f['final_q'][:,:,1:4]/f['final_q'][:,:,0,None];errs['velocity']=float(np.max(abs(uq(fields)-uq(delta))));assert errs['velocity']<1e-8
    # Negative guard checks: unsupported particle radius, negative K, dt,
    # negative water, radial momentum; atomic inputs remain unchanged.
    guards=[];q,s,z,m,p0,*_=init(scenario='cold_seed');rec=q101.q83.forcing(100.,100.)[0];bad=q.copy();bad[0,0,1:4]+=m.xyz[0];badW=q.copy();badW[0,0,5]=-1
    for label,qq,rr,kw in [('radius_high',q,rec,dict(r=40e-6)),('negative_K',q,rec,dict(K=-1.)),('negative_dt',q,[-1.,*rec[1:]],{}),('negative_water',badW,rec,{}),('radial',bad,rec,{})]:
        old=qq.copy();oldS=s.copy()
        try:step(qq,s,z,m,rr,**kw)
        except (ValueError,RuntimeError,ArithmeticError) as e:guards.append((label,str(e)))
        else:raise AssertionError(label)
        assert np.array_equal(old,qq) and np.array_equal(oldS,s)
    heldout=[write_npz(P/'heldout-cumulative.npz',fields)]
    out=dict(archiveCases=len(r['cases']),arrays=arrcount,assertedScalars=checks,maxima=maxima,sampledLocalColumnChecks=scalarChecks,Q107StaticColumns=staticN,heldout=held,gauge=errs,guards=guards,heldoutArchive=heldout,sourceSHA={str(v.relative_to(D)):sha(v) for v in (P/'model.py',P/'experiment.py',P/'verify.py',P/'results.json')})
    (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('verified',checks,'arrays',arrcount,'local samples',scalarChecks,'Q107 static',staticN,'gauge',errs,flush=True)
if __name__=='__main__':main()
