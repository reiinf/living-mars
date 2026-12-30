import model as m,numpy as np,json,hashlib,subprocess
from scipy.io import netcdf_file
from pathlib import Path
P=Path(__file__).parent
sha=lambda x:hashlib.sha256(x).hexdigest()
files={k:sha((P/k).read_bytes()) for k in ('profile.nc','modern-dry-moist.nc','500hPa-dry-moist.nc')}
with netcdf_file(P/'profile.nc','r',mmap=False) as ff:
    profiles={v:(ff.variables['Press.'+v].data.astype(float).copy(),ff.variables['temp.'+v].data.astype(float).copy()) for v in ('6hPa','500hPa')}
js="import {spectralLW} from "+json.dumps((m.Q13/'non-gray.mjs').resolve().as_uri())+";const a=JSON.parse(process.argv[1]);console.log(JSON.stringify(a.map(d=>{let r=spectralLW(d.Ts,d.Ta,d.pc/100,{pressureMbar:d.p/100,weights:d.w,meanMolarMass:d.mm,epsSurface:d.eps});return {olr:r.olr,down:r.downLW[0],up:r.upLW[0],surface:r.netLWsurface,air:r.netLWlayers.reduce((a,b)=>a+b,0),domain:r.domain}})));"
def node(spec):return json.loads(subprocess.check_output(['node','--input-type=module','-e',js,json.dumps(spec)]))
rows=[];x=.953;mm=x*.0440095+(1-x)*.0280134
for label,name in [('6hPa','modern-dry-moist.nc'),('500hPa','500hPa-dry-moist.nc')]:
    p,T=profiles[label];w=np.r_[p[:-1]-p[1:],p[-1]]/p[0];t=np.r_[(T[:-1]+T[1:])/2,T[-1]];assert abs(w.sum()-1)<1e-12;tm=float(w@t);pd=float(p[0]);pc=x*pd
    with netcdf_file(P/name,'r',mmap=False) as ff:
        data={k:ff.variables[k].data.astype(float).copy() for k in ff.variables};assert np.array_equal(data['Press'],p)
    observed={}
    for variant in ('dry','moist'):
        v={k:data[variant+'_'+k] for k in ('RadDwFluxLW','RadUwFluxLW','RadDwFluxSW','RadUwFluxSW')};U,D,O=float(v['RadUwFluxLW'][0]),float(v['RadDwFluxLW'][0]),float(v['RadUwFluxLW'][-1]);ASR=float(v['RadDwFluxSW'][-1]-v['RadUwFluxSW'][-1]);groundSW=float(v['RadDwFluxSW'][0]-v['RadUwFluxSW'][0]);alpha=(U+D-O)/U
        observed[variant]=dict(upLW=U,downLW=D,OLR=O,ASR=ASR,surfaceSW=groundSW,airSW=ASR-groundSW,airSWfraction=(ASR-groundSW)/ASR,effectiveGrayAlpha=alpha,effectiveGrayTK=(D/(alpha*m.SIG))**.25)
    pr=pd/100*(1-np.cumsum(w)+.5*w)*(x+(1-x)*.75)/(.95+.05*.75);d=dict(Ts=float(T[0]),Ta=[tm],pc=pc,p=pd,w=[1.],mm=mm,eps=1.);row=dict(profile=label,pressurePa=pd,surfaceTK=float(T[0]),airMassMeanTK=tm,reference=observed,fullLayerMidpointMaxMbar=float(pr.max()),lowTableClampedMassFraction=float(w[pr<m.PP[0]].sum()))
    if np.max(pr)>m.PP[-1]:
        try:m.single_lw([T[0]],[tm],[pc],[pd],mm=mm,eps=1.);raise AssertionError('outside source pressure accepted')
        except ValueError:pass
        row['status']='reject Q13 pressure domain; no extrapolation'
    else:
        scalar=node([d,dict(d,Ta=t.tolist(),w=w.tolist())]);row['Q13single'],row['Q13full']=scalar;sf,af,olr,dn,up,pr1=m.single_lw([T[0]],[tm],[pc],[pd],mm=mm,eps=1.);assert max(abs(float(olr[0])-scalar[0]['olr']),abs(float(dn[0])-scalar[0]['down']))<1e-8
        q=min(10000,max(600,pc));alpha=2*(1-1/(1+.75*.004*q**.4551));up=m.SIG*T[0]**4;down=alpha*m.SIG*tm**4;row['Q83gray']=dict(alpha=alpha,up=float(up),down=float(down),olr=float((1-alpha)*up+down));row['status']='bounded modern fixed-profile comparison, independent model not measurement'
    rows.append(row)
# Actual Q13 Node parity, 32 deterministic heldout non-tabulated temperatures/pressures, same single layer.
rng=np.random.default_rng(89177);n=32;Ts=rng.uniform(180,305,n);Ta=rng.uniform(151,290,n);pd=rng.uniform(100,30000,n);pc=pd*rng.uniform(.85,.96,n);s,a,o,d,u,pr=m.single_lw(Ts,Ta,pc,pd,eps=.96);cases=[dict(Ts=float(v),Ta=[float(t)],pc=float(c),p=float(q),w=[1.],mm=m.MM,eps=.96) for v,t,c,q in zip(Ts,Ta,pc,pd)];ref=node(cases);errs={k:float(np.max(abs(a0-np.array([x[k] for x in ref])))) for k,a0 in [('surface',s),('air',a),('olr',o),('down',d),('up',u)]};assert max(errs.values())<1e-8
print(json.dumps(dict(sourceFiles=files,sourceDOI='10.34474/data.jmsj.21118705 CC BY 4.0 Takahashi et al. 2023',profiles=rows,parityCases=n,parityErrorsWm2=errs),indent=2,allow_nan=False))
