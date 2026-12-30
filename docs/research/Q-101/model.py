"""Q101 bounded moist two-layer pressure-coordinate thermal bridge; no horizontal PDE."""
from pathlib import Path
import sys,importlib.util,json,hashlib,math,io,zipfile
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q95=load('q101_q95',D/'Q-95/model.py');col=load('q101_q62',D/'Q-62/column.py');q89=q95.q89;q83=q95.q83
p=replace(col.P,R=q95.R);th=col.th;g=p.g;CS=col.CS;CD=col.CD;XC=q83.XCO2;MM=q89.MM
M=col.q55.M

def moist_lw(Ts,T,q):
    s=q[:,0];W=q[:,5];D=s-W;V=q[:,6]
    if np.any(D<=0) or np.any(W/D>.01):raise ValueError('trace dry optical range: total water <=1% dry mass')
    if np.all(W==0):
        sf,af,o,d,u,pr=q95.layers_lw([Ts],[T],[s]);return sf[0],af[0],o[0],pr[0]
    T=np.asarray(T,float)
    if np.any((T<q89.TT[0])|(T>q89.TT[-1])) or not 1<=Ts<=500:raise ValueError('spectral T domain')
    # True hydrostatic overburden including finite co-moving condensate; no water/cloud opacity. Dry CO2 stock defines N.
    Pb=g*s.sum();Pi=g*s[1];mid=np.array([(Pb+Pi)/2,Pi/2])/100;xgas=XC*p.R*D/(p.R*D+p.Rv*V);pr=mid*(xgas+(1-xgas)*.75)/(.95+.05*.75)
    if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('spectral pressure midpoint outside table')
    it=np.clip(np.searchsorted(q89.TT,T)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pr)-1,0,len(q89.PP)-2);ft=(T-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pr/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];a=fp[:,None];K=q89.K;k0=K[it,ip]+a*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+a*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));N=XC*D[:,None]/MM*q89.NA/1e4
    al,au=-np.expm1(-1.66*N*k);Bs=q89.planck_groups([Ts])[0];Bl,Bu=q89.planck_groups(T);eps=.96;Di=au*Bu;Ds=al*Bl+(1-al)*Di;Us=eps*Bs+(1-eps)*Ds;Ui=(1-al)*Us+al*Bl;Utop=(1-au)*Ui+au*Bu;down=Ds.sum();up=eps*q89.SIG*Ts**4+(1-eps)*down;surf=down-up;low=(Us+Di-Ui-Ds).sum();upper=(Ui-Utop-Di).sum();olr=Utop.sum()+eps*(q89.SIG*Ts**4-Bs.sum());assert abs(surf+low+upper+olr)<1e-10
    return surf,np.array([low,upper]),olr,pr

def init(dry,T,bank,seed=0.):
    if not 0<=seed<=1 or not math.isfinite(bank) or bank<0:raise ValueError('finite bank')
    W=np.array([0.,bank*seed]);q=np.zeros((2,8));q[:,0]=dry+W;q[:,5]=W;pp=col.q55.layer_params(q,p)
    for j in range(2):
        kind='ice' if T[j]<=th.TM else 'liquid';v=float(th.th.sat_v(np.array([T[j]]),np.array([q[j,0]]),np.array([W[j]]),pp[j],kind)[0]);c=W[j]-v;q[j,6]=v;q[j,7]=c if kind=='liquid' else 0.;q[j,4]=p.cp*dry[j]*T[j]+v*th.phase_enthalpy(T[j],'vapour',p)+(c*th.phase_enthalpy(T[j],kind,p) if c else 0.)
    q,_=col.q55.project(q,p);s=col.ground.surface_state(bank*(1-seed),T[0],T[0],M,p,CS,CD);return q,s

def book(q,s,z):
    a=col.inventory(q,s,p);a[2]+=g*z*(a[0]+a[1]);return a

def radiation(q,s,h,S,alb,enabled=True,contact=True):
    a=col.geometry(q,p);T=a['T'];Ts,Td,L=col.ground.surface_decode(s,p,CS,CD);Ts=float(Ts[0]);Td=float(Td[0]);q0=q.copy();s0=s.copy()
    if enabled:
        sr,ar,olr,pr=moist_lw(Ts,T,q);ASR=(1-alb)*S;frac=(q[:,0]-q[:,5]);frac/=frac.sum();H=q95.SENS*(Ts-T[0]) if contact else 0.;C=q95.COND*(Ts-Td) if contact else 0.;F=h*(.08*ASR*frac+ar);F[0]+=h*H;Fs=h*(.92*ASR+sr-H-C);Fd=h*C
    else:ASR=olr=H=C=Fs=Fd=0.;F=np.zeros(2);pr=np.zeros(2)
    r=q.copy();ss=s.copy();r[:,4]+=F;ss[0,1]+=Fs;ss[0,2]+=Fd;r,_=col.q55.project(r,p);col.ground.surface_decode(ss,p,CS,CD);ledger=col.account(q0,r,p);net=h*(ASR-olr);err=abs(F.sum()+Fs+Fd-net);assert err<1e-7 and ledger['residual']<1e-5
    return r,ss,dict(ASR=h*ASR,OLR=h*olr,incident=h*S,layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,sensible=h*H,conductive=h*C,radWork=ledger['work'],radPhi=ledger['mass_phi']),ledger['residual'],pr

def step(q,s,z,h,S,alb,mix=1e-4,fall=1e-4,k=3e-7,settle=1e-5,enabled=True):
    start=book(q,s,z);qa=q.copy();q,fl,led=col.vertical(q,p,h,mix,fall);vertW=sum(x['work'] for x in led);vertP=sum(x['mass_phi'] for x in led);vertErr=max(x['residual'] for x in led);vertH=q[:,4]-qa[:,4]
    q,s,rad,radErr,pr=radiation(q,s,h,S,alb,enabled,contact=enabled);qa=q.copy();ss=s.copy();pp=col.q55.layer_params(q,p)[0];r,s,fg=col.ground.exchange(q[:1],s,M,pp,h,CS,CD,k,settle);q[0]=r[0];q,_=col.q55.project(q,p);gl=col.account(qa,q,p);groundH=q[:,4]-qa[:,4];b=book(q,s,z);res=b-start;res[2]-=rad['ASR']-rad['OLR']
    if np.any((q[:,5]/(q[:,0]-q[:,5]))>.01):raise ValueError('trace range exceeded at step end')
    flow=dict(**rad,vertWork=vertW,vertPhi=vertP,vertH=vertH,groundWork=gl['work'],groundPhi=gl['mass_phi'],groundH=groundH,groundThermal=float(s[0,1]-ss[0,1]),vapour_up=fl['vapour_up'],ice_fall=fl['ice_fall'],liquid_fall=fl['liquid_fall'],swap=fl['swap'],**{k:float(fg[k][0]) for k in ('evaporated','deposited','ice_settled','liquid_settled')})
    return q,s,flow,res,max(vertErr,radErr,gl['residual']),pr

def inputs():
    mesh,z,dry,T,u=q95.q84.setup();assert np.count_nonzero(u)==0
    with np.load(D/'Q-53/mesh-320.npz') as f:
        assert np.array_equal(f['xyz'],mesh.xyz) and np.array_equal(f['meshArea'],mesh.area);bank=f['coefficientPerExactCellArea']*1600*.5*.1;support=f['validSupportFraction'].copy()
    ids={int(np.argmin(dry[:,0])),int(np.argmax(dry[:,0])),int(np.argmax(bank)),int(np.argmin(support)),int(np.argmin(abs(support-.5))),int(np.argmax(mesh.xyz[:,2])),int(np.argmin(mesh.xyz[:,2])),int(np.argmax(mesh.xyz[:,0])),int(np.argmin(mesh.xyz[:,0]))};ids.update(np.random.default_rng(1012026).choice(mesh.n,8,replace=False).tolist())
    return mesh,z,dry,T,bank,support,np.array(sorted(ids))

def dry_parity():
    mesh,z,dry,T,bank,support,ids=inputs();u=np.zeros((mesh.n,2,3));Ts=T[:,0].copy();Td=Ts.copy();record=q83.forcing(100.,100.)[0];Tn,Tsn,Tdn,flow,diag=q95.heat(dry,T,u,z,Ts,Td,mesh,record,True);S=q83.sun(mesh,record);lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);maxerr=np.zeros(5)
    for j in range(mesh.n):
        q,s=init(dry[j],T[j],0.);r,ss,f,err,pr=radiation(q,s,100.,S[j],alb[j]);a=col.geometry(r,p);t,td,L=col.ground.surface_decode(ss,p,CS,CD);e=np.array([np.max(abs(a['T']-Tn[j])),abs(t[0]-Tsn[j]),abs(td[0]-Tdn[j]),np.max(abs(f['layerHeat']-flow['layerHeat'][j])),abs(f['radWork']-flow['sourceWork'][j])]);maxerr=np.maximum(maxerr,e)
    assert max(maxerr[:3])<1e-9 and max(maxerr[3:])<1e-5
    return dict(cells=mesh.n,errors=dict(zip(('airK','surfaceK','deepK','layerHeatJm2','workJm2'),maxerr.tolist())))

def run(scenario='warm',seed=0.,seconds=3600.,dt=300.,mix=1e-4,fall=1e-4,k=3e-7,settle=1e-5):
    if scenario not in ('warm','cold') or not all(math.isfinite(x) and x>=0 for x in (seed,seconds,dt,mix,fall,k,settle)) or seed>1 or seconds<=0 or dt<=0 or (scenario=='warm' and seed):raise ValueError('finite known controls')
    mesh,z,dry,T,bank,support,ids=inputs();T=T.copy();T[:,1]=210. if scenario=='cold' else T[:,1];a=mesh.area[ids];records=q83.forcing(seconds,dt);lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);S=[q83.sun(mesh,r) for r in records];qs=[];ss=[];q0=[];s0=[];acc=[];maxr=np.zeros(3);inter=0.;prange=[math.inf,-math.inf];peakI=0.
    for j in ids:
        q,s=init(dry[j],T[j],bank[j],seed);q0.append(q.copy());s0.append(s[0].copy());start=book(q,s,z[j]);flow={}
        for record,sun in zip(records,S):
            h=record[0];q,s,f,r,err,pr=step(q,s,z[j],h,sun[j],alb[j],mix,fall,k,settle);inter=max(inter,err);prange=[min(prange[0],float(pr.min())),max(prange[1],float(pr.max()))]
            for k0,v in f.items():flow[k0]=flow.get(k0,0.)+v
            resid=book(q,s,z[j])-start;resid[2]-=flow['ASR']-flow['OLR'];maxr=np.maximum(maxr,np.maximum(abs(r),abs(resid)));peakI=max(peakI,float(q[1,5]-q[1,6]-q[1,7]))
        qs.append(q);ss.append(s[0]);acc.append(flow)
    q=np.array(qs);s=np.array(ss);q0=np.array(q0);s0=np.array(s0);b0=np.array([book(q0[i],s0[i:i+1],z[j]) for i,j in enumerate(ids)]);b=np.array([book(q[i],s[i:i+1],z[j]) for i,j in enumerate(ids)]);acc={k:np.asarray([v[k] for v in acc]) for k in acc[0]};glob0=a@b0;glob=a@b;net=a@(acc['ASR']-acc['OLR']);r=glob-glob0;r[2]-=net;rel=abs(r)/np.maximum(1,abs(glob0));assert max(rel)<1e-10 and max(maxr[:2])<1e-8 and maxr[2]<1e-3
    geom=[col.geometry(v,p) for v in q];geom0=[col.geometry(v,p) for v in q0];Tg=np.array([v['T'] for v in geom]);Z=np.array([v['z_interface'] for v in geom]);Z0=np.array([v['z_interface'] for v in geom0]);Ts=np.array([col.ground.surface_decode(s[i:i+1],p,CS,CD)[0][0] for i in range(len(s))]);I=q[:,:,5]-q[:,:,6]-q[:,:,7];I0=q0[:,:,5]-q0[:,:,6]-q0[:,:,7]
    return dict(config=dict(scenario=scenario,seed=seed,seconds=seconds,dt=dt,mix=mix,fall=fall,k=k,settle=settle),indices=ids.tolist(),sampledArea=float(a.sum()),initialBook=glob0.tolist(),finalBook=glob.tolist(),globalResidualRelative=rel.tolist(),maxLocalResidual=maxr.tolist(),interfaceResidualJm2=inter,opacityMidpointMbar=prange,flows={k:(a@v).tolist() for k,v in acc.items()},final=dict(vaporKg=(a@q[:,:,6]).tolist(),iceKg=(a@I).tolist(),liquidKg=(a@q[:,:,7]).tolist(),initialIceKg=(a@I0).tolist(),surfaceWaterKg=float(a@s[:,0]),peakUpperIceKgM2=peakI,airMinK=Tg.min(axis=0).tolist(),airMaxK=Tg.max(axis=0).tolist(),surfaceMinK=float(Ts.min()),surfaceMaxK=float(Ts.max()),interfaceShiftRangeM=[float((Z-Z0).min()),float((Z-Z0).max())]),spatial={k:v.tolist() for k,v in dict(q0=q0,s0=s0,q=q,s=s,z=z[ids],T=Tg,Z=Z,Z0=Z0,support=support[ids],bank=bank[ids],**acc).items()})

def sha(x):return hashlib.sha256(x).hexdigest()
def main():
    dry=dry_parity();print('dry parity',dry,flush=True);configs=[dict(),dict(scenario='cold'),dict(scenario='cold',seed=.5),dict(scenario='cold',seed=.5,fall=0.),dict(scenario='cold',seed=.5,dt=150.)];ck=P/'.checkpoints';ck.mkdir(exist_ok=True);results=[]
    for j,cfg in enumerate(configs):
        file=ck/f'case{j}.json';identity=dict(cfg=cfg,modelSha=sha(Path(__file__).read_bytes()))
        if file.exists():saved=json.loads(file.read_text());assert saved['identity']==identity;r=saved['result']
        else:
            r=run(**cfg);temp=file.with_suffix('.tmp');temp.write_text(json.dumps(dict(identity=identity,result=r),allow_nan=False));temp.replace(file)
        X={k:np.asarray(v,dtype='<f8') for k,v in r['spatial'].items()};assert all(np.all(np.isfinite(v)) for v in X.values());f=P/f'spatial-case{j}.npz'
        with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
            for k,v in sorted(X.items()):
                b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
        with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(X) and all(ff[k].tobytes()==v.tobytes() for k,v in X.items())
        assert f.stat().st_size<=800000;r['spatial']={k:dict(shape=list(v.shape),sha256=sha(v.tobytes())) for k,v in X.items()};r['archive']=dict(name=f.name,size=f.stat().st_size,sha256=sha(f.read_bytes()));results.append(r);print(j,r['final'],r['globalResidualRelative'],flush=True)
    inputs={str(q.relative_to(D)):sha(q.read_bytes()) for q in (D/'Q-95/model.py',D/'Q-84/experiment.py',D/'Q-89/model.py',D/'Q-13/energy/opacity.json',D/'Q-62/column.py',D/'Q-55/column.py',D/'Q-49/sphere/thermo.py',D/'Q-45/warm-column/model.py',D/'Q-53/mesh-320.npz',D/'Q-59/terrain-320.npz',D/'Q-83/model.py',D/'Q-66/sphere/core.py')};(P/'results.json').write_text(json.dumps(dict(scope='Q95 dry spectral source/Q62 coupled moist two-layer local columns; no horizontal PDE or IX',modelSha=sha(Path(__file__).read_bytes()),sourceSha=inputs,dryParity=dry,cases=results),indent=2,allow_nan=False))
if __name__=='__main__':main()
