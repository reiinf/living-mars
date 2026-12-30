"""Q83 actual Q77 source / Q66 dynamics with finite gray TOA ledger."""
from pathlib import Path
import sys,json,hashlib,subprocess,math,io,zipfile,os
import numpy as np
import importlib.util
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q83_q77',D/'Q-77/model.py');base=importlib.util.module_from_spec(spec);sys.modules[spec.name]=base;spec.loader.exec_module(base)
p=base.p;q66=base.q66;ground=base.ground
XCO2=json.loads((D/'Q-59/snapshot.json').read_text())['drySpecies']['co2']['moleFraction']
SOL=88775.;SIG=5.670374419e-8

def forcing(seconds,dt,day=300.):
    if not all(math.isfinite(x) for x in (seconds,dt,day)) or seconds<0 or dt<=0:raise ValueError('finite time')
    js="import {orbit,OB,DAY} from "+json.dumps((D/'Q-11/energy/thermal.mjs').as_uri())+";const [sec,dt,d]=process.argv.slice(1).map(Number);let r=[];for(let t=0;t<sec;){let h=Math.min(dt,sec-t),tm=t+h/2,o=orbit(d+tm/DAY);r.push([h,tm,o.ls,o.swNormal,OB]);t+=h;}console.log(JSON.stringify(r));"
    return json.loads(subprocess.check_output(['node','--input-type=module','-e',js,str(seconds),str(dt),str(day)]))

def sun(m,record):
    h,tm,ls,S,ob=record;d=math.asin(math.sin(math.radians(ob))*math.sin(math.radians(ls)));lon=-2*math.pi*tm/SOL
    normal=np.array([math.cos(d)*math.cos(lon),math.cos(d)*math.sin(lon),math.sin(d)])
    return S*np.maximum(0.,m.xyz@normal)

def radiation(q,s,z,m,record,alpha_scale=1.,enabled=True):
    if not math.isfinite(alpha_scale) or not 0<=alpha_scale<=1:raise ValueError('bounded gray sensitivity')
    h=record[0];sig,u,T,P,w,v,d,i,C,R,L=q66.quantities(q,p,z);Ts,Td,Ls=ground.surface_decode(s,p,base.CS,base.CD)
    # Dry-mass weight times initial homogeneous dry mole fraction, not total-mixture local partial pressure.
    raw=XCO2*p.g*d;pc=np.clip(raw,600.,10000.);tau=.004*pc**.4551;alpha=2*(1-1/(1+.75*tau))*alpha_scale
    if np.any(raw<600.):raise ValueError('below dry 6mbar scenario range')
    lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);eps=.96
    S=sun(m,record);ASR=(1-alb)*S;sw_air=.08*ASR;sw_surface=ASR-sw_air
    LW=eps*SIG*Ts**4;dn=alpha*SIG*T**4;refl=(1-eps)*dn;olr=(1-alpha)*(LW+refl)+dn
    sr=sw_surface+eps*dn-LW;ar=sw_air+alpha*(LW+refl)-2*dn
    if not enabled:ASR[:]=olr[:]=sr[:]=ar[:]=0.
    assert np.max(abs(sr+ar-ASR+olr))<1e-10
    r=q.copy();ss=s.copy();r[:,4]+=h*ar;ss[:,1]+=h*sr
    if enabled:r=q66.phase(r,p,z)
    q66.quantities(r,p,z);ground.surface_decode(ss,p,base.CS,base.CD)
    err=np.max(abs((r[:,4]-q[:,4])+(ss[:,1]-s[:,1])-h*(ASR-olr)))
    return r,ss,dict(ASR=h*ASR,OLR=h*olr,surface=h*sr,air=h*ar,incident=h*S),dict(closure=float(err),above100=int(np.count_nonzero(raw>10000)),alphaRange=[float(alpha.min()),float(alpha.max())],solarClosure=float(m.area@S/m.area.sum()-record[3]/4))

def run(scenario='warm',wfrac=.1,seconds=3600.,dt=300.,enabled=True,alpha_scale=1.,dynamics=True):
    records=forcing(seconds,dt);m,z,q,s,support,_,_=base.setup(scenario,wfrac);wall=np.zeros(m.n);q0=q.copy();s0=s.copy();a=m.area
    b0=base.inventory(q,s,z,m,p,wall);scale=np.maximum(1.,abs(b0));acc={k:np.zeros(m.n) for k in ('ASR','OLR','surface','air','incident','evaporated','deposited','ice_settled','liquid_settled','H','G','net','adv','relJsource')};stats=dict(radLocalMax=0.,sourceLocalMax=[0.]*4,globalMax=[0.]*4,maxSolarClosure=0.,above100CellSteps=0,stages=0,torque=0.,maxDonor=0.);hist=[]
    def cb(**r):
        nonlocal wall
        wall-=r['dt']*r['j_source'];stats['stages']+=1
    for record in records:
        h,t,*_=record
        q,s,rad,diag=radiation(q,s,z,m,record,alpha_scale,enabled)
        for k,v in rad.items():acc[k]+=v
        stats['radLocalMax']=max(stats['radLocalMax'],diag['closure']);stats['maxSolarClosure']=max(stats['maxSolarClosure'],abs(diag['solarClosure']));stats['above100CellSteps']+=diag['above100']
        q,s,src=base.source(q,s,z,m,p,h)
        for k in ('evaporated','deposited','ice_settled','liquid_settled','H','G','net','adv','relJsource'):acc[k]+=src[k]
        stats['sourceLocalMax']=np.maximum(stats['sourceLocalMax'],src['localResidual']).tolist()
        if dynamics:
            q,log=q66.run(q,z,m,p,h,active=True,dtmax=h,on_flux=cb,entropy_guard=True)
            stats['torque']+=log['terrain_torque_Nms'];stats['maxDonor']=max(stats['maxDonor'],max(log['gross_donor_max_total_dry_vapour_ice_liquid']))
        energy=float(a@(acc['ASR']-acc['OLR']));target=b0.copy();target[2]+=energy;now=base.inventory(q,s,z,m,p,wall)
        stats['globalMax']=np.maximum(stats['globalMax'],abs(now-target)/scale).tolist();hist.append(dict(time=t+h/2,netTOAJ=energy,**base.summary(q,s,z,m,p,wall)))
    b=base.inventory(q,s,z,m,p,wall);target=b0.copy();target[2]+=float(a@(acc['ASR']-acc['OLR']));assert max(stats['globalMax'])<1e-10
    assert abs(stats['torque']+a@wall)/scale[3]<1e-10 and stats['radLocalMax']<1e-5
    return dict(config=dict(scenario=scenario,wfrac=wfrac,seconds=seconds,dt=dt,enabled=enabled,alpha_scale=alpha_scale,dynamics=dynamics),initialBook=b0.tolist(),finalBook=b.tolist(),targetBook=target.tolist(),stats=stats,flows={k:float(a@v) for k,v in acc.items()},history=hist,final=base.summary(q,s,z,m,p,wall),records=records,spatial={k:v.tolist() for k,v in dict(q0=q0,s0=s0,q=q,s=s,z=z,wall=wall,support=support,**acc).items()})

def sha(x):return hashlib.sha256(x).hexdigest()

def main():
    configs=[dict(enabled=False),dict(),dict(dt=150.),dict(alpha_scale=.5),dict(dynamics=False),dict(scenario='cold_contact'),dict(scenario='cold_contact',enabled=False),dict(wfrac=0.)]
    ck=P/'.checkpoints';ck.mkdir(exist_ok=True);cases=[];arr={}
    for j,cfg in enumerate(configs):
        f=ck/f'case{j}.json';identity=dict(config=cfg,modelSha=sha(Path(__file__).read_bytes()))
        if f.exists():saved=json.loads(f.read_text());assert saved['identity']==identity;r=saved['result']
        else:
            r=run(**cfg);tmp=f.with_suffix('.tmp');tmp.write_text(json.dumps(dict(identity=identity,result=r),allow_nan=False));tmp.replace(f)
        meta={}
        for k,v in r['spatial'].items():
            x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));name=f'case{j}_{k}';arr[name]=x;meta[k]=dict(key=name,shape=list(x.shape),sha256=sha(x.tobytes()))
        r['spatial']=meta;cases.append(r);print(j,r['final'],flush=True)
    f=P/'spatial.npz'
    with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
        for k,x in sorted(arr.items()):
            b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
    with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(arr) and all(ff[k].tobytes()==v.tobytes() for k,v in arr.items())
    inputs={str(q.relative_to(D)):sha(q.read_bytes()) for q in (D/'Q-77/model.py',D/'Q-66/sphere/core.py',D/'Q-45/warm-column/model.py',D/'Q-59/snapshot.json',D/'Q-59/results.json',D/'Q-59/terrain-320.npz',D/'Q-53/mesh-320.npz',D/'Q-70/model.py',D/'Q-11/energy/thermal.mjs')}
    result=dict(scope='conditional dry-gray weather; no IX',XCO2=XCO2,sourceSha=inputs,modelSha=sha(Path(__file__).read_bytes()),archiveSha=sha(f.read_bytes()),arrays=len(arr),cases=cases)
    (P/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False))
if __name__=='__main__':main()
