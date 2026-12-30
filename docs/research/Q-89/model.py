"""Q89 bounded Q13 dry spectral transfer in actual Q83 weather stand."""
from pathlib import Path
import sys,importlib.util,json,hashlib,math,io,zipfile,subprocess
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q89_q83',D/'Q-83/model.py');q83=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q83;spec.loader.exec_module(q83)
p=q83.p;SIG=q83.SIG;NA=6.02214076e23;MM=q83.base.Q59['dryMolarMassGmol']/1000
Q13=D/'Q-13/energy';tab=json.loads((Q13/'opacity.json').read_text());TT=np.array(tab['temperatureK']);PP=np.array(tab['pressureMbar']);K=np.array(tab['logCrossSectionCm2']);bands=tab['bands'];idx=[];weight=[]
for j,b in enumerate(bands):
    if b['lo']>=400 and b['hi']<=1800:
        idx.extend([j]*b['n']);weight.extend(b['w'])
idx=np.array(idx);weight=np.array(weight);assert len(idx)==K.shape[-1]
# Exact Q13 Planck fractions, 8-point Gauss-Legendre band quadrature, integer-K interpolation.
GX=np.array([-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363]);GW=np.array([.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763]);H=6.62607015e-34;C=299792458.;KB=1.380649e-23
lo=np.array([b['lo'] for b in bands]);hi=np.array([b['hi'] for b in bands]);mid=(lo+hi)/2;half=(hi-lo)/2;nu=(mid[:,None]+half[:,None]*GX)*100
Ts_grid=np.arange(1,501)[:,None,None];xx=H*C*nu[None,:,:]/(KB*Ts_grid);B=(math.pi*2*H*C*C*nu**3*100)[None,:,:]/np.expm1(np.minimum(xx,700));B=np.where(xx>700,0,B);f=(B@GW)*half/(SIG*Ts_grid[:,0,:]**4);s=f.sum(axis=1);f/=np.maximum(1,s)[:,None];FT=np.vstack((np.zeros((1,len(bands))),f));FT[0,0]=1

def planck_groups(T):
    T=np.asarray(T,float);i=np.minimum(499,np.floor(T).astype(int));f=T-i;return (SIG*T**4)[:,None]*(FT[i]+f[:,None]*(FT[i+1]-FT[i]))[:,idx]*weight

def single_lw(Ts,Ta,pc,pdry,mm=MM,eps=.96):
    Ts,Ta,pc,pdry=(np.atleast_1d(np.asarray(x,float)) for x in (Ts,Ta,pc,pdry))
    if not all(np.all(np.isfinite(x)) for x in (Ts,Ta,pc,pdry)) or np.any((Ts<1)|(Ts>500)) or np.any((Ta<TT[0])|(Ta>TT[-1])) or np.any(pdry<=0) or np.any((pc<0)|(pc>pdry)) or not .01<=eps<=1 or not .01<=mm<=.1:raise ValueError('finite dry spectral domain')
    # Q13 total pressure midlayer, effective air/self broadening, in mbar.
    pr=pdry/200*(pc/pdry+(1-pc/pdry)*.75)/(.95+.05*.75)
    if np.any((pr<PP[0])|(pr>PP[-1])):raise ValueError('outside actual Q13 pressure midpoint table; no extrapolation')
    it=np.clip(np.searchsorted(TT,Ta)-1,0,len(TT)-2);ip=np.clip(np.searchsorted(PP,pr)-1,0,len(PP)-2);ft=(Ta-TT[it])/(TT[it+1]-TT[it]);fp=np.log(pr/PP[ip])/np.log(PP[ip+1]/PP[ip]);f=ft[:,None];g=fp[:,None];a0=K[it,ip]+g*(K[it,ip+1]-K[it,ip]);a1=K[it+1,ip]+g*(K[it+1,ip+1]-K[it+1,ip]);k=10**(a0+f*(a1-a0));N=pc[:,None]/p.g/mm*NA/1e4
    absorp=-np.expm1(-1.66*N*k);Bs=planck_groups(Ts);Ba=planck_groups(Ta);D=(absorp*Ba).sum(axis=1);up=eps*SIG*Ts**4+(1-eps)*D;absorbed=(absorp*(eps*Bs+(1-eps)*absorp*Ba)).sum(axis=1);surf=D-up;air=absorbed-2*D;olr=up-absorbed+D
    assert np.max(abs(surf+air+olr))<1e-10
    return surf,air,olr,D,up,pr

def spectral_radiation(q,s,z,m,record,alpha_scale=1.,enabled=True):
    if alpha_scale!=1 or not enabled:raise ValueError('spectral control uses native Q13 opacity; gray separate')
    h=record[0];sig,u,T,P,w,v,d,i,C,R,L=q83.q66.quantities(q,p,z);Ts,Td,Ls=q83.ground.surface_decode(s,p,q83.base.CS,q83.base.CD);pdry=p.g*d;pc=q83.XCO2*pdry
    rs,ra,olr,down,up,pr=single_lw(Ts,T,pc,pdry)
    # Exact Q83 SW and albedo, held fixed to isolate longwave sensitivity.
    lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);S=q83.sun(m,record);ASR=(1-alb)*S;sr=.92*ASR+rs;ar=.08*ASR+ra
    r=q.copy();ss=s.copy();r[:,4]+=h*ar;ss[:,1]+=h*sr;r=q83.q66.phase(r,p,z);q83.q66.quantities(r,p,z);q83.ground.surface_decode(ss,p,q83.base.CS,q83.base.CD)
    err=np.max(abs((r[:,4]-q[:,4])+(ss[:,1]-s[:,1])-h*(ASR-olr)))
    return r,ss,dict(ASR=h*ASR,OLR=h*olr,surface=h*sr,air=h*ar,incident=h*S),dict(closure=float(err),above100=int(np.count_nonzero(pc>10000)),alphaRange=None,solarClosure=float(m.area@S/m.area.sum()-record[3]/4))

def sha(x):return hashlib.sha256(x).hexdigest()

def run(method,**cfg):
    orig=q83.radiation
    try:
        if method=='spectral':q83.radiation=spectral_radiation
        elif method!='gray':raise ValueError('method')
        r=q83.run(**cfg);r['method']=method;return r
    finally:q83.radiation=orig

def main():
    configs=[('spectral',dict(seconds=3600.)),('gray',dict(seconds=10800.)),('spectral',dict(seconds=10800.)),('spectral',dict(seconds=10800.,dt=150.))]
    ck=P/'.checkpoints';ck.mkdir(exist_ok=True);results=[]
    for j,(method,cfg) in enumerate(configs):
        file=ck/f'case{j}.json';identity=dict(method=method,cfg=cfg,modelSha=sha(Path(__file__).read_bytes()))
        if file.exists():saved=json.loads(file.read_text());assert saved['identity']==identity;r=saved['result']
        else:
            r=run(method,**cfg);temp=file.with_suffix('.tmp');temp.write_text(json.dumps(dict(identity=identity,result=r),allow_nan=False));temp.replace(file)
        X={k:np.asarray(v,dtype='<f8') for k,v in r['spatial'].items()};assert all(np.all(np.isfinite(v)) for v in X.values());f=P/f'spatial-case{j}.npz'
        with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
            for k,v in sorted(X.items()):
                b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
        with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(X) and all(ff[k].tobytes()==v.tobytes() for k,v in X.items())
        assert f.stat().st_size<=800000
        r['spatial']={k:dict(shape=list(v.shape),sha256=sha(v.tobytes())) for k,v in X.items()};r['archive']=dict(name=f.name,size=f.stat().st_size,sha256=sha(f.read_bytes()));results.append(r);print(j,method,r['final'],flush=True)
    inputs={str(q.relative_to(D)):sha(q.read_bytes()) for q in (D/'Q-83/model.py',D/'Q-83/results.json',D/'Q-13/energy/non-gray.mjs',D/'Q-13/energy/opacity.json',D/'Q-77/model.py',D/'Q-66/sphere/core.py',D/'Q-45/warm-column/model.py',D/'Q-59/results.json',D/'Q-59/snapshot.json',D/'Q-59/terrain-320.npz',D/'Q-53/mesh-320.npz',D/'Q-11/energy/thermal.mjs')};(P/'results.json').write_text(json.dumps(dict(scope='Q13 bounded dry spectral table sensitivity, no IX',modelSha=sha(Path(__file__).read_bytes()),sourceSha=inputs,cases=results),indent=2,allow_nan=False))
if __name__=='__main__':main()
