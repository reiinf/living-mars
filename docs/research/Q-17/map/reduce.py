#!/usr/bin/env python3
"""Compute 24 conditional, area-weighted sectors. Raw data and no-data cells are never republished."""
import argparse, gzip, hashlib, json
from pathlib import Path
import numpy as np
from math import sin, radians
HERE=Path(__file__).resolve().parent
def sha(x): return hashlib.sha256(x).hexdigest()
def load_tes(cache,name,geometry):
    f=cache/(name+'.img.slice');b=f.read_bytes();s=geometry[name]
    if sha(b)!=s['slice_sha256']: raise ValueError(f'wrong data slice: {name}')
    if sha((cache/(name+'.lbl')).read_bytes())!=s['label_sha256']: raise ValueError(f'wrong label: {name}')
    return np.frombuffer(b,dtype=s['dtype']).reshape(10*s['ppd'],360*s['ppd'])
def weights(n,start=-50):
    edges=np.deg2rad(start-np.arange(10*n+1,dtype=float)/n)
    return (np.sin(edges[:-1])-np.sin(edges[1:]))[:,None]
def section(v,lo,e,n):
    # PDS TAS and web MOLA both have west edge -180 and east-positive axes.
    j=((int(e)+180)%360)*n;i=(-50-int(lo)-5)*n
    return v[i:i+5*n,j:j+30*n]
def stat(v,w,ok=None):
    if ok is None:ok=np.ones(v.shape,dtype=bool)
    ww=np.broadcast_to(w,v.shape);v0=v[ok];w0=ww[ok];good=w0.sum()
    if good==0:return {'coverage':0.,'n':0,'mean':None,'p10p50p90':None,'spatialSD':None}
    ii=np.argsort(v0);c=np.cumsum(w0[ii]);qs=v0[ii][np.searchsorted(c,c[-1]*np.array([.1,.5,.9]))]
    m=np.sum(w0*v0)/good
    return {'coverage':min(1.,float(good/ww.sum())),'n':int(len(v0)),'mean':float(m),'p10p50p90':[float(x) for x in qs],'spatialSD':float(np.sqrt(np.sum(w0*(v0-m)**2)/good))}
def maketable(repo,cache):
    man=json.loads((HERE/'sources.json').read_text());geom=man['tes']
    alb=load_tes(cache,'global_albedo_8ppd',geom)
    vals={p:load_tes(cache,'global_ti_'+p+'_2007',geom) for p in ('night','day','msk_day','msk_night')}
    assert set(np.unique(vals['msk_day']))=={0,1} and set(np.unique(vals['msk_night']))=={0,1}
    m=(repo/'assets/mola-height.bin').read_bytes()
    if sha(m)!=man['molaSHA256']: raise ValueError('MOLA checksum')
    zm=np.frombuffer(m,dtype='u1').reshape(360,720).astype(float)*125.-10000.
    z=zm[280:300]
    o=gzip.decompress((repo/'docs/research/Q-14/surface/coarse-derived.json.gz').read_bytes())
    if sha(o)!=man['omegaUncompressedSHA256']: raise ValueError('OMEGA checksum')
    ob=json.loads(o)['maps']['fig3Composite']['bins']
    q16=json.loads((repo/'docs/research/Q-16/carbon/subgrid.json').read_text())
    out=[]
    for lo in [-60,-55]:
      i=-50-lo-5;wg=weights(2)[2*i:2*(i+5)]
      norm=stat(np.exp(-z[2*i:2*(i+5)]/10300.),wg)['mean']
      for e in range(0,360,30):
        g=section(z,lo,e,2);s=stat(g,wg);p=stat(np.exp(-g/10300.)/norm,wg)
        orig=next(col for t in q16['targets'] if t['latitude']==[lo,lo+5] for col in t['conditions'][0]['sector'] if col['longitudeEast'][0]%360==e)
        if abs(p['mean']-orig['pFactorRelative'])>1e-10 or abs(s['mean']-orig['zMeanM'])>1e-8: raise ValueError('Q16 disagrees')
        sector=next(b['stats'] for b in ob if b['latMin']==lo and b['lonMinEast']==e)
        a=sector['main']; ok=a['mean'] is not None and a['coverage']>=.7
        aRange=[v['mean'] for v in sector.values() if v['mean'] is not None and v['coverage']>=.7]
        aSens=[max(0.,min(aRange)*.75-.005),min(1.,max(aRange)*1.25+.005)] if ok else None
        albv=section(alb,lo,e,8);wa=weights(8)[8*i:8*(i+5)];tAlb=stat(albv,wa,np.isfinite(albv)&(albv>0)&(albv<=1))
        tt={p:section(v,lo,e,20) for p,v in vals.items()};wt=weights(20)[20*i:20*(i+5)]
        good={p:(tt['msk_'+p]==1)&(tt[p]>=5)&(tt[p]<=5000) for p in ('day','night')}
        ss={p:stat(tt[p],wt,good[p]) for p in good}
        cj=good['day']&good['night'];common=stat(tt['day'].astype(float)-tt['night'],wt,cj)
        out.append(dict(id=f'b{(lo+90)//5:02d}-e{e:03d}',bandIndex=(lo+90)//5,latDeg=lo+2.5,lonEastDeg=e+15,lonEast=[e,e+30],lat=[lo,lo+5],bandWeight=1/12,globalAreaFraction=(sin(radians(lo+5))-sin(radians(lo)))/24,
          zMeanM=s['mean'],zP10P50P90M=s['p10p50p90'],pFactorRelative=p['mean'],pFactorRelativeP10P50P90=p['p10p50p90'],
          bareAlbedo=a['mean'] if ok else None,bareAlbedoCoverage=min(1.,a['coverage']) if ok else 0.,omegaFigureAreaFraction=min(1.,a['coverage']),omegaSpatialSD=a['spatialSD'],omegaConditionalRange=aSens,tesNumericLambert=tAlb,
          thermalInertia=ss['night']['mean'],thermalInertiaCoverage=ss['night']['coverage'],thermalInertiaP10P50P90=ss['night']['p10p50p90'],night=ss['night'],day=ss['day'],commonDayMinusNight=common))
    return {'schema':'q17-bare-sector-forcing-v1','referenceCommit':man['referenceCommit'],'longitudeConvention':'east-positive [0,360), half-open, planetocentric; row 0 north; PDS/encoded MOLA west edge -180E, OMEGA west edge 0E','fields':{'pFactorRelative':'multiply existing Q15 zonal pressure; altitude sensitivity H=10300m not observed local pressure','bareAlbedo':'coverage-qualified OMEGA A45-like surface bolometric figure mean, remaining area unknown; different albedo for any frost','tesNumericLambert':'independent PDS TES Lambert numeric product; coverage means finite raster pixels, source interpolation/clear fraction unknown','thermalInertia':'surface apparent nightside TES TI J m^-2 K^-1 s^-0.5 only on noninterpolated support; not a subsurface measurement','commonDayMinusNight':'day minus night apparent TI on intersection, not a layer property or error sigma'},'sectors':out}
def main():
 p=argparse.ArgumentParser();p.add_argument('repository',type=Path);p.add_argument('input_cache',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 a.out.write_text(json.dumps(maketable(a.repository,a.input_cache),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
