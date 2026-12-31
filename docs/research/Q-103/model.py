"""IX dry diagnostic adapter: actual canonical scalar stocks, Q59 remap, Q61 actual Q37.
No global liquid inventory can be inferred from IX's local 1m² columns.
"""
import json, hashlib, sys, importlib.util, math, zipfile, io
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent; D=P.parent; ROOT=P.parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q59=load('q103_q59',D/'Q-59/model.py');q37=load('q103_q37',D/'Q-37/core/thermo.py');q89=load('q103_q89',D/'Q-89/model.py')
snap=json.loads((P/'snapshots.json').read_text());g=q59.g;R=q59.R;A=q59.A
sha=lambda b:hashlib.sha256(b).hexdigest()
MOLAR=8.31446261815324
keys=list(snap['speciesMolarMass']);masses=np.array([snap['speciesMolarMass'][k]['molarMass']/1000 for k in keys])
zgrid=-10000+125*np.arange(256,dtype=float)
def histograms(m,sub=4):
    # Q59/Q53 edge-sign assignment, same source and quadrature cell weighting.
    tree=cKDTree(m.xyz);vec=q59.q53.inward(m);nlat,nlon=360*sub,720*sub
    lons=np.deg2rad(-180+(np.arange(nlon)+.5)*360/nlon);c=np.cos(lons);s=np.sin(lons)
    area=q59.q53.area_rows(nlat,nlon);hist=np.zeros((m.n,256));cols=np.arange(nlon)//sub
    for j in range(nlat):
        lat=np.deg2rad(90-(j+.5)*180/nlat);pts=np.column_stack((np.cos(lat)*c,np.cos(lat)*s,np.full(nlon,np.sin(lat))))
        dest=q59.q53.locate(pts,m,tree,vec);h=q59.z[j//sub,cols].astype(int)
        np.add.at(hist,(dest,h),area[j])
    assert np.all(hist.sum(axis=1)>0) and abs(hist.sum()/A-1)<1e-13
    return hist
def normalize(s,m,hist):
    T=s['tempC']+273.15;Pbar=s['pressurePa'];assert T>0 and Pbar>0
    kg=np.array([s['drySpecies'][k]['kgM2'] for k in keys]);n=kg/masses;massfraction=kg/kg.sum();x=n/n.sum();mm=kg.sum()/n.sum()
    assert abs(g*kg.sum()/Pbar-1)<2e-14 and abs(mm*1000-s['dryMeanMolarMass'])<1e-10
    assert np.max(abs(x-np.array([s['drySpecies'][k]['moleFraction'] for k in keys])))<1e-14
    Rd=MOLAR/mm;H=Rd*T/g;w=np.exp(-zgrid/H)
    # Exact canonical Q59 native source area; independent of mesh quadrature.
    native=q59.hips.pieces(q59.z,q59.rowarea)[1];pref=Pbar*A/(native@w)
    nativeP=pref*w;valid=native>0;naiveBias=float(native@w/A-1)
    accum=hist@w;hmean=(hist@zgrid)/hist.sum(axis=1)
    sigma=pref*accum/m.area/g;zeff=-H*np.log(g*sigma/pref)
    # Separate literal-mean terrain equilibrium (not using incompatible mass/z).
    aw=np.exp(-hmean/H);prefmean=Pbar*m.area.sum()/(m.area@aw);sigmamean=prefmean*aw/g
    comp=sigma[:,None]*massfraction[None,:];Pcell=g*sigma
    err=np.max(abs(m.area@comp-kg*A)/np.maximum(1,kg*A))
    assert err<2e-13
    # Conditional surface and air T same at initialization; actual surface T not globally known.
    pr=Pcell/200*(x[0]+(1-x[0])*.75)/(.95+.05*.75)
    pr_native=nativeP/200*(x[0]+(1-x[0])*.75)/(.95+.05*.75)
    gate=(pr>=q89.PP[0])&(pr<=q89.PP[-1])&(T>=q89.TT[0])&(T<=q89.TT[-1])
    gate_native=valid&(pr_native>=q89.PP[0])&(pr_native<=q89.PP[-1])&(T>=q89.TT[0])&(T<=q89.TT[-1])
    lw=None
    if np.all(gate):
        f=q89.single_lw(np.full(m.n,T),np.full(m.n,T),Pcell*x[0],Pcell,mm=mm)
        lw=dict(down=f[3],OLR=f[2],air=f[1],surface=f[0],up=f[4])
        assert np.max(abs(lw['surface']+lw['air']+lw['OLR']))<1e-9
    elif np.any(gate):
        # Only valid cells can be evaluated. Mask preserved, no fallback/clipping.
        f=q89.single_lw(np.full(gate.sum(),T),np.full(gate.sum(),T),Pcell[gate]*x[0],Pcell[gate],mm=mm)
        assert np.max(abs(f[0]+f[1]+f[2]))<1e-9
    r=dict(age=s['age'],type=s['type'],T=T,PbarPa=Pbar,Rd=Rd,meanMolarMass=mm,
      oxygenMolFraction=float(x[keys.index('o2')]),CO2MolFraction=float(x[0]),dryMassKg=kg.sum()*A,
      Hm=H,referencePa=float(pref),nativePminMaxPa=[float(nativeP[valid].min()),float(nativeP[valid].max())],
      meshPminMaxPa=[float(Pcell.min()),float(Pcell.max())],naiveMassBias=naiveBias,
      maxSpeciesResidualRelative=float(err),meanTerrainMassL1=float(m.area@abs(sigma-sigmamean)/(m.area@sigma)),
      maxEffectiveHeightDeltaM=float(np.max(abs(zeff-hmean))),
      nativeEffectiveMidpressureMbarRange=[float(pr_native[valid].min()),float(pr_native[valid].max())],meshEffectiveMidpressureMbarRange=[float(pr.min()),float(pr.max())],
      meshGateValid=int(gate.sum()),meshGateTotal=m.n,nativeGateAreaFrac=float(native[gate_native].sum()/A),
      meshGateAreaFrac=float(m.area[gate].sum()/m.area.sum()),
      conditionalLW=None if lw is None else {k:float(m.area@v/m.area.sum()) for k,v in lw.items()},
      canonicalWaterSupport='three local 1m² columns, unknown global inventory; absent from dry diagnostic stand',
      wetMean=s['wetMean'],canonicalSites=s['sites'])
    arrays=dict(pressurePa=Pcell,sigma=sigma,sigmaMean=sigmamean,zMean=hmean,zEff=zeff,speciesKgM2=comp,
      moleFraction=x,massFraction=massfraction,midpressureMbar=pr,gate=gate.astype(np.uint8))
    if lw is not None:arrays.update(lw)
    return r,arrays
def archive(name,arrays):
    # Deterministic lossless NPZ with no serialized Python objects.
    path=P/name
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
      for k,v in sorted(arrays.items()):
        v=np.asarray(v);assert np.all(np.isfinite(v))
        b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
    assert path.stat().st_size<800000
    with np.load(path,allow_pickle=False) as ff:assert all(ff[k].tobytes()==np.asarray(v).tobytes() for k,v in arrays.items())
    return dict(name=name,bytes=path.stat().st_size,sha256=sha(path.read_bytes()))
def actual_run(m,r,X,mode,seconds):
    p=q37.Parameters(R=r['Rd'],g=g) # Fixed stand cp=735; not mixture-calibrated.
    sig=X['sigma'].copy();z=X['zEff'].copy()
    if mode=='mean-matched':sig=X['sigmaMean'].copy();z=X['zMean'].copy()
    elif mode=='mean-mismatch':z=X['zMean'].copy()
    elif mode=='flat-mismatch':z*=0
    elif mode=='perturbed':
      f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2]
      sig*=1+.006*f;sig*=r['dryMassKg']/(m.area@sig)
    elif mode!='effective':raise ValueError(mode)
    q=q37.state(sig,r['T'],m,p,z=z)
    stats=dict(stages=0,maxSpeciesLedger=0.,maxMassScatter=0.,maxEnergyScatter=0.,grossDonorFraction=0.)
    def div(v):return (np.bincount(m.r,weights=v,minlength=m.n)-np.bincount(m.l,weights=v,minlength=m.n))/m.area
    def callback(**k):
      dt=k['dt'];stats['stages']+=2
      for fld,old,a,b,y,out in [('mass','old_sigma','mass_flux1','mass_flux2','stage1_sigma','final_sigma'),('energy','old_energy','energy_flux1','energy_flux2','stage1_energy','final_energy')]:
        xx=k[old];scale=max(1.,np.max(abs(xx)));dd1=div(k[a]);dd2=div(k[b]);res=max(np.max(abs(k[y]-xx-dt*dd1)),np.max(abs(k[out]-xx-dt/2*(dd1+dd2))))/scale
        key='max'+fld.title()+'Scatter';stats[key]=max(stats[key],float(res))
      for x,F in [(k['old_sigma'],k['mass_flux1']),(k['stage1_sigma'],k['mass_flux2'])]:
        donor=(np.bincount(m.l,weights=np.maximum(F,0),minlength=m.n)+np.bincount(m.r,weights=np.maximum(-F,0),minlength=m.n))
        stats['grossDonorFraction']=max(stats['grossDonorFraction'],float(np.max(dt*donor/(m.area*x))))
      # Species ratios remain fixed under homogeneous passive-mass interpretation only.
      for frac in X['massFraction']:
        if not frac:continue
        ledger=np.max(abs(k['final_sigma']*frac-k['old_sigma']*frac-dt/2*div((k['mass_flux1']+k['mass_flux2'])*frac)))/max(1.,np.max(abs(k['old_sigma']*frac)))
        stats['maxSpeciesLedger']=max(stats['maxSpeciesLedger'],float(ledger))
    out,info=q37.run(q,z,m,p,seconds,axial=True,on_flux=callback)
    sn,u,T,_=q37.vars(out,p,z);mass0=m.area@sig
    K0=(m.area@sig)*X['massFraction'];K1=(m.area@sn)*X['massFraction']
    rec=dict(age=r['age'],mode=mode,seconds=seconds,windRMS=float(np.sqrt(m.area@np.sum(u*u,axis=1)/m.area.sum())),
       windMax=float(np.linalg.norm(u,axis=1).max()),maxDeltaT=float(np.max(abs(T-r['T']))),
       massL1frac=float(m.area@abs(sn-sig)/mass0),drySpeciesRelativeResidual=float(np.max(abs(K1-K0)/np.maximum(1.,K0))),
       initialCanonicalMassRelative=float(mass0/r['dryMassKg']-1),zeroAtmosphericWater=True,**stats,**info)
    return rec,dict(z=z,initial=q,final=out,velocity=u,temperature=T,sigmaFinal=sn)
def main():
  m=q37.Mesh(2,R);hist=histograms(m,4)
  geom=archive('geometry.npz',dict(xyz=m.xyz,area=m.area,areaByHeight=hist,heightBins=zgrid))
  rows=[];runs=[]
  for i,s in enumerate(snap['snapshots']):
    r,X=normalize(s,m,hist);r['archive']=archive(f'input-{i}.npz',X)
    print('input',i,r['age'],r['meshGateValid'],r['naiveMassBias'],flush=True)
    rows.append(r)
    # One short matched dry run for all snapshots, plus selected contrasts.
    controls=[('effective',600.)]
    if s['type']=='user observation time':controls += [(k,600.) for k in ['mean-matched','mean-mismatch','flat-mismatch','perturbed']]
    if s['type']=='heldout':controls += [('perturbed',217.)]
    for j,(mode,seconds) in enumerate(controls):
      rec,rx=actual_run(m,r,X,mode,seconds);rec['archive']=archive(f'run-{i}-{j}.npz',rx);runs.append(rec)
      print('run',i,mode,rec['windRMS'],flush=True)
  inputs=['data/world.json','data/observation-clock.json','assets/mola-height.bin','src/world.js','src/atmosphere.js','src/app.js','docs/research/Q-59/model.py','docs/research/Q-59/terrain-320.npz','docs/research/Q-59/snapshot.json','docs/research/Q-53/remap.py','docs/research/Q-37/core/thermo.py','docs/research/Q-89/model.py','docs/research/Q-13/energy/opacity.json']
  data=dict(scope='IX read-only diagnostic; shadow Q59/Q89/Q61 explicit dry assumptions; cannot apply live',inputSha={k:sha((ROOT/k).read_bytes()) for k in inputs},snapshotsSha=sha((P/'snapshots.json').read_bytes()),modelSha=sha(Path(__file__).read_bytes()),Q89table=dict(T=[float(q89.TT[0]),float(q89.TT[-1])],effectiveMidpressureMbar=[float(q89.PP[0]),float(q89.PP[-1])]),geometry=geom,inputs=rows,runs=runs)
  (P/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
