"""Finite-volume Q101 mixing/terminal settling sensitivity, with a dilute CO2 proxy.
No tuning, cloud microphysics, resolved vertical flow, or IX change.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;ROOT=P.parent
spec=importlib.util.spec_from_file_location('q107_q101',ROOT/'Q-101/model.py')
q101=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q101;spec.loader.exec_module(q101)
col=q101.col;p=q101.p;g=p.g;RCO2=8.3144598/.0440095;ICE=917.
# Laesecke & Muzny (2017), Eq (4), Table 2; returns Pa s (source mPa s).
A=(1749.354893188350,-369.069300007128,5423856.34887691,-2.21283852168356,-269503.247933569,73145.021531826,5.34368649509278)
def viscosity(T):
    if not math.isfinite(T) or not 100<=T<=2000:raise ValueError('NIST dilute CO2 temperature domain')
    a,b,c,d,e,f,h=A;rt=T**(1/3)
    return .001*1.0055*math.sqrt(T)/(a+b*T**(1/6)+c*math.exp(d*rt)+(e+f*rt)*math.exp(-rt)+h*math.sqrt(T))
def drag(T,P,r):
    # Low-Re sphere, slip coefficient Montmessin 2004 §30; pure CO2 transport proxy.
    if not all(map(math.isfinite,(T,P,r))) or not 155<=T<=310 or not 20<=P<=20000 or not .1e-6<=r<=35e-6:raise ValueError('Q107 particle/pressure/temperature experiment domain')
    mu=viscosity(T);rho=P/(RCO2*T);lam=mu/P*math.sqrt(math.pi*RCO2*T/2);kn=lam/r
    slip=1+kn*(1.246+.42*math.exp(-.87/kn));v0=2*g*(ICE-rho)*r*r/(9*mu);v=v0*slip
    Re=2*r*rho*v/mu;Mach=v/math.sqrt(1.3*RCO2*T)
    if Re>.3 or Mach>.01:raise ValueError('creeping/low Mach sphere guard')
    return dict(v=v,vStokes=v0,lambdaM=lam,Kn=kn,slip=slip,rho=rho,mu=mu,Re=Re,Mach=Mach)
def mass_factors(q):
    G=col.geometry(q,p);m=q[:,0];h=G['scale'];Pi=G['Pb'][1];Pb=G['Pb'][0]
    # Isothermal co-moving hydrostatic effective gas pressure/density (Q62 geometry).
    # rho_total = P/(g*H). Density jump allowed; harmonic centroid-interface conductance.
    rho=np.array([Pi/(g*h[0]),Pi/(g*h[1])]);dist=np.array([G['z_interface']-G['z_mean'][0],G['z_mean'][1]-G['z_interface']]);assert np.all(dist>0)
    factor=1/np.sum(dist/rho) # G/K = 1/(distance_l/rho_l + distance_u/rho_u)
    return G,float(factor),float(Pb/(g*h[0]*m[0])),float(Pi/(g*h[1]*m[1]))
def equal_packet(q,dt,K):
    if not math.isfinite(K) or not math.isfinite(dt) or min(dt,K)<0:raise ValueError('finite nonnegative mixing K,dt')
    q,_=col.q55.project(q,p);m=q[:,0];G,c,_,_=mass_factors(q);k=K*c;relax=k*(1/m[0]+1/m[1]);f=(m[0]*m[1]/sum(m))*(-math.expm1(-relax*dt));diff=q[0]*(f/m[0])-q[1]*(f/m[1]);diff[0]=0.;r=q.copy();r[0]-=diff;r[1]+=diff;r,_=col.q55.project(r,p)
    return r,dict(swap=f,vapour_up=float(diff[6]),conductance=k,relax=relax,interfaceKfactor=c),col.account(q,r,p)
def ice_rate(q,j,r):
    G,c,lower,upper=mass_factors(q);factor=[lower,upper][j];dr=drag(float(G['T'][j]),float(G['Pb'][j]),r)
    return factor*dr['v'],dict(**dr,factor=factor,rate=factor*dr['v'])
def physical_step(q,s,z,dt,S,alb,K,r,*,k=3e-7,radiation=True,settle=True,fall=True):
    start=q101.book(q,s,z);qa=q.copy();q,flow,mixled=equal_packet(q,dt,K)
    # Recompute hydrostatic pressure after actual mixing before terminal settling; ice only.
    rate,L=ice_rate(q,1,r);L['rate']=rate if fall else 0.;q2,fl,led=col.vertical(q,p,dt,0.,L['rate']);assert q[1,7]==0 and fl['liquid_fall']==0
    assert fl['ice_fall']<=max(0.,q[1,5]-q[1,6]-q[1,7])+1e-14
    flow.update(ice_fall=fl['ice_fall'],fallRate=L['rate'],fallV=L['v'],fallKn=L['Kn'],fallRe=L['Re'],vertW=mixled['work']+sum(x['work'] for x in led),vertPhi=mixled['mass_phi']+sum(x['mass_phi'] for x in led));q=q2;flow['vertH']=q[:,4]-qa[:,4]
    q,s,rad,radErr,pr=q101.radiation(q,s,dt,S,alb,radiation,contact=radiation);qa=q.copy();ss=s.copy();rate,L=ice_rate(q,0,r);rate=rate if settle else 0.;assert q[0,7]==0
    pp=col.q55.layer_params(q,p)[0];r0,s,fg=col.ground.exchange(q[:1],s,q101.M,pp,dt,q101.CS,q101.CD,k,rate);q[0]=r0[0];q,_=col.q55.project(q,p);gl=col.account(qa,q,p);flow.update(**rad,settleRate=rate,settleV=L['v'],settleKn=L['Kn'],settleRe=L['Re'],groundW=gl['work'],groundPhi=gl['mass_phi'],groundH=q[:,4]-qa[:,4],groundThermal=float(s[0,1]-ss[0,1]),**{k:float(fg[k][0]) for k in ('evaporated','deposited','ice_settled','liquid_settled')})
    final=q101.book(q,s,z);res=final-start;res[2]-=rad['ASR']-rad['OLR'];err=max(mixled['residual'],radErr,gl['residual'],max(x['residual'] for x in led));assert np.all(q[:,5]/(q[:,0]-q[:,5])<=.01) and q[:,7].max()==0 and max(abs(res[:2]))<1e-8 and abs(res[2])<1e-3 and err<1e-5
    return q,s,flow,res,err

def cases():
    # Q101 17 declared cells, same upper 210 K and finite half-bank; no change in initial state.
    return [dict(name='small_quiescent',K=.01,r=1.5e-6),dict(name='coarse_quiescent',K=.01,r=3e-6),dict(name='coarse_daytime',K=1000.,r=3e-6),dict(name='coarse_daytime_halfdt',K=1000.,r=3e-6,dt=150.),dict(name='large_Phoenix_analogue',K=.01,r=35e-6),dict(name='no_transfers',K=0.,r=1.5e-6,fall=False,settle=False)]

def run(K,r,dt=300.,seconds=3600.,fall=True,settle=True,ids_override=None,pressure_scale=1.,bank_scale=1.,seed=.5,upperT=210.):
    mesh,z,dry,T,bank,support,ids=q101.inputs();T=T.copy();T[:,1]=upperT;dry=dry*pressure_scale;bank=bank*bank_scale
    if ids_override is not None:ids=np.array(ids_override,dtype=int)
    a=mesh.area[ids];records=q101.q83.forcing(seconds,dt);lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);S=[q101.q83.sun(mesh,x) for x in records];q0=[];s0=[];qs=[];ss=[];flow=[];rates=[];res=[];ledger=[]
    for j in ids:
        q,s=q101.init(dry[j],T[j],bank[j],seed);q0.append(q.copy());s0.append(s[0].copy());start=q101.book(q,s,z[j]);f={};rr=np.zeros(3);err=0.;rs=[]
        for record,sun in zip(records,S):
            q,s,F,rr0,e=physical_step(q,s,z[j],record[0],sun[j],alb[j],K,r,fall=fall,settle=settle);err=max(err,e)
            rs.append([F[i] for i in ('fallRate','settleRate','fallV','settleV','fallKn','settleKn','fallRe','settleRe','relax','conductance','interfaceKfactor')]);
            for k,v in F.items():
                if k not in ('fallRate','settleRate','fallV','settleV','fallKn','settleKn','fallRe','settleRe','relax','conductance','interfaceKfactor'):f[k]=f.get(k,0)+v
            d=q101.book(q,s,z[j])-start;d[2]-=f['ASR']-f['OLR'];rr=np.maximum(rr,np.maximum(abs(rr0),abs(d)))
        qs.append(q);ss.append(s[0]);flow.append(f);rates.append(rs);res.append(rr);ledger.append(err)
    q0,s0,q,s=np.array(q0),np.array(s0),np.array(qs),np.array(ss);I=q[:,:,5]-q[:,:,6]-q[:,:,7];I0=q0[:,:,5]-q0[:,:,6]-q0[:,:,7];F={k:np.array([f[k] for f in flow]) for k in flow[0]};rates=np.array(rates);b0=np.array([q101.book(q,s[None,:],z[j]) for q,s,j in zip(q0,s0,ids)]);b1=np.array([q101.book(q,s[None,:],z[j]) for q,s,j in zip(q,s,ids)]);d=a@(b1-b0);d[2]-=a@(F['ASR']-F['OLR']);rel=abs(d)/np.maximum(1,abs(a@b0));assert max(rel)<1e-10
    cfg=dict(K=K,r=r,dt=dt,seconds=seconds,fall=fall,settle=settle,pressure_scale=pressure_scale,bank_scale=bank_scale,seed=seed,upperT=upperT)
    result=dict(config=cfg,sampledArea=float(a.sum()),globalResidualRelative=rel.tolist(),maxLocalResidual=np.max(res,axis=0).tolist(),interfaceResidual=float(max(ledger)),initialIceKg=(a@I0).tolist(),finalIceKg=(a@I).tolist(),finalVaporKg=(a@q[:,:,6]).tolist(),finalSurfaceWaterKg=float(a@s[:,0]),initialWaterKg=float(a@b0[:,1]),flows={k:(a@v).tolist() for k,v in F.items()},rateMin=rates.min(axis=(0,1)).tolist(),rateMax=rates.max(axis=(0,1)).tolist())
    archive=dict(q0=q0,s0=s0,q=q,s=s,a=a,z=z[ids],ids=ids,bank=bank[ids],rates=rates,**F)
    return result,archive

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def save(name,ar):
    f=P/(name+'.npz');
    with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
        for k,v in sorted(ar.items()):
            x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
    assert f.stat().st_size<=800000
    return dict(name=f.name,size=f.stat().st_size,sha256=sha(f))
def main():
    res=[];mesh,z,dry,T,bank,support,ids=q101.inputs();T[:,1]=210.;baseline=[]
    for j in ids:
        q,s=q101.init(dry[j],T[j],bank[j],.5);G,c,lo,up=mass_factors(q);m=q[:,0]
        baseline.append([G['Pb'][0],G['Pb'][1],G['scale'][0],G['scale'][1],.0001*min(m)/c,.0001/up,.00001/lo,drag(float(G['T'][1]),float(G['Pb'][1]),3e-6)['v']])
    B=np.array(baseline);observ=[]
    for Tobs,Pobs in [(208.85,522),(190,150),(210,600),(230,1000),(230,10000)]:
        for r in (0.1e-6,1e-6,1.5e-6,3e-6,35e-6):
            try:d=drag(Tobs,Pobs,r)
            except ValueError as e:d=dict(rejected=str(e))
            observ.append(dict(T=Tobs,P=Pobs,r=r,**d))
    for case in cases():
        cfg=case.copy();n=cfg.pop('name');r,a=run(**cfg);r['name']=n;r['archive']=save(n,a);res.append(r);print(n,r['flows']['ice_fall'],r['finalIceKg'],r['rateMin'][:2],r['rateMax'][:2],flush=True)
        # Save verified progress after every case, not only entire sweep.
        (P/'results.partial.json').write_text(json.dumps(res,indent=2,allow_nan=False))
    # Independent pressure sensitivity with same lower/upper geometry mass split and finite small scaled bank.
    for n,ps,bs in [('lower_pressure',.05,.05),('intermediate_pressure',.25,.25)]:
        cfg=dict(K=1000.,r=3e-6,dt=137.,seconds=733.,pressure_scale=ps,bank_scale=bs,ids_override=[120,242],upperT=190.)
        r,a=run(**cfg);r['name']=n;r['archive']=save(n,a);res.append(r);print(n,r['flows']['ice_fall'],r['finalIceKg'],r['rateMin'][:2],r['rateMax'][:2],flush=True)
    out=dict(scope='Bounded terminal sphere transport and conditional finite diffusion on actual Q101 vertical column; not a weather model or IX',cases=res,baselineRates=dict(columns=['PbPa','PiPa','lowerScaleM','upperScaleM','equivK_m2_s_initial','equivUpperFall_m_s_initial','equivGroundSettle_m_s_initial','sphere3um_v_m_s_initial'],mins=B.min(0).tolist(),maxs=B.max(0).tolist(),cells=len(ids),archive=save('initial-rate-diagnostics',dict(baseline=B,ids=ids))),ratesColumns=['fallRate','settleRate','fallV','settleV','fallKn','settleKn','fallRe','settleRe','relax','conductance','interfaceKfactor'],dragGrid=observ,sourceSha={str(f.relative_to(ROOT)):sha(f) for f in [ROOT/'Q-101/model.py',ROOT/'Q-101/spatial-case2.npz',ROOT/'Q-62/column.py',ROOT/'Q-55/column.py',ROOT/'Q-45/warm-column/model.py',ROOT/'Q-49/sphere/thermo.py',ROOT/'Q-84/experiment.py',ROOT/'Q-53/mesh-320.npz',Path(__file__)]});(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'results.partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
