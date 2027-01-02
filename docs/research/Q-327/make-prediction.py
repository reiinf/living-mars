#!/usr/bin/env python3
"""Project frozen Q75A columns onto the landing site. No observation input or model integration."""
from pathlib import Path
import argparse, csv, hashlib, io, json
import numpy as np

def sha(b): return hashlib.sha256(b).hexdigest()
def pinned(path,want):
    b=path.read_bytes()
    if sha(b)!=want: raise ValueError(f'input hash mismatch: {path}')
    return b

def build(root):
    q=root/'docs/research/Q-75'; manifest=json.loads(pinned(q/'nominal-series-manifest.json','2c6cffd50c00ec0809b67087d864fd00bb053b6f5bd8a8abcd7e61b5acc6f6cc'))
    arrays={k:[] for k in manifest['arrays']}
    for chunk in manifest['chunks']:
        with np.load(io.BytesIO(pinned(q/chunk['name'],chunk['sha'])), allow_pickle=False) as d:
            for k,v in arrays.items(): v.append(d[k])
    a={k:np.concatenate(v) for k,v in arrays.items()}
    for k,meta in manifest['arrays'].items():
        if list(a[k].shape)!=meta['shape'] or sha(a[k].tobytes())!=meta['sha']: raise ValueError(k)
    ls=a['Ls']; y=a['columns']; cap=a['capE15']
    assert np.all(np.diff(ls)>0) and np.array_equal(ls,y[:,0]) and len(ls)==1374
    mola=np.frombuffer(pinned(root/'assets/mola-height.bin','991d406ae23768199d91be16dc2c49b1921428329a4f45ec2bf5418a5a4a8616'),dtype=np.uint8).reshape(360,720)
    w=np.diff(np.sin(np.deg2rad(np.arange(-90,91,5))))/2
    # Q11 mesh: latitude area weights; MOLA byte * 125 – 10,000 metres.
    j=int((4.50238417+90)//5); assert j==18
    rows=np.arange((90-5)*2,90*2); row_w=np.cos(np.deg2rad(90-(rows+.5)/2))
    z=float(np.average((125.*mola[rows]-10000).mean(axis=1),weights=row_w))
    def field(n): return y[:,1+36*n:1+36*(n+1)]
    c,i,ice,ta,pt,pc=(field(n) for n in (0,1,2,4,5,6)); p=pt[:,j]; g=3.71; Rco2=8.31446261815324/.0440095
    assert np.max(abs(p-g*(c[:,j]+i[:,j])))<2e-10
    # Effective gas constant from actual *mass* and *mole* fractions in the archived mixture.
    Rgas=Rco2*(c[:,j]/(c[:,j]+i[:,j]))/(pc[:,j]/p)
    assert np.all((Rgas>Rco2)&(Rgas<210))
    z_sensor=-2613.426+1.2; h=Rgas*ta[:,j]/g
    hydro=np.exp((z-z_sensor)/h); const=np.exp((z-z_sensor)/10300.)
    centers=np.arange(.5,360); interp=lambda v: np.interp(centers,ls,v,period=360)
    # Station Pa are predictions, not fitted to average observed pressure.
    series=np.stack([centers,interp(p*hydro),interp(p*const),interp(np.mean(p)*hydro),interp(p),interp(ta[:,j])],axis=1)
    # Independent replay of existing *known* GRS and HEND mass constraints, no new holdout.
    dims=(36,);R=3389500.; area=4*np.pi*R**2
    hemi=np.stack([(ice[:,:18]@w[:18]),(ice[:,18:]@w[18:])],axis=1)[:,::-1]*area/1e15
    assert np.allclose(hemi,cap,rtol=1e-13,atol=2e-14)
    report=json.loads(pinned(q/'results.json','68deae79449e7fedd3355469515590b09a4f217d7fdb7e9a300a506c93c93b4a'))
    obs=json.loads(pinned(root/'docs/research/Q-70/observations.json','1024a1715c26ff51e529d170b674a7008f3fc212f978ed3ab40cacbefc8ff067'))
    ref=next(r for r in report['runs'] if r.get('kappa')==1e7 and r.get('stepsPerYear')==1374 and r.get('phase'))
    grn=float(np.interp(337.5,ls,cap[:,0],period=360));grs=float(np.interp(142.5,ls,cap[:,1],period=360))
    assert np.allclose([grn,grs],[ref['GRSatObservedPhaseE15'][k] for k in ('north','south')],rtol=1e-13)
    # Native uniformly spaced model time, sorted Ls is a cyclic permutation, no observing-site phases here.
    reg=ice[:,6:8]@w[6:8]/sum(w[6:8]); hend=[]
    for o in obs['HEND']['regional50to60S']:
        s=o['Ls']; idx=int(np.argmin(abs((ls-s+180)%360-180))); distance=abs((np.arange(len(ls))-idx+len(ls)//2)%len(ls)-len(ls)//2)
        window=(distance<10*1374/686.98); v=float(reg[window].mean()); target=o['kgM2']
        hend.append({'Ls_deg':s,'n_model_times':int(window.sum()),'model_kg_m2':v,'observed_kg_m2':target,'relative_difference':v/target-1,'inside_12pct_screen':abs(v/target-1)<=.12})
    assert np.allclose([o['model_kg_m2'] for o in hend],ref['HENDsouth50_60_at135_145'],rtol=1e-13)
    # Matched latitude footprints, rather than all southern cells. Evaluate at reported phase
    # AND at a centered 20 Earth-day operator (the exact day boundaries in the publication are unavailable).
    exp_mass=[]
    for edge,theta,target,u in [(50,160.,6.6,.6),(60,166.,6.1,.6)]:
        n=(90-edge)//5; inventory=(ice[:,:n]@w[:n])*area/1e15
        idx=int(np.argmin(abs((ls-theta+180)%360-180))); distance=abs((np.arange(len(ls))-idx+len(ls)//2)%len(ls)-len(ls)//2)
        instant=float(np.interp(theta,ls,inventory,period=360)); centered=float(inventory[distance<10*1374/686.98].mean())
        peak=int(np.argmax(inventory))
        exp_mass.append({'south_latitudes_deg':[edge,90],'Ls_deg':theta,'observed_1e15kg':target,'reported_error_1e15kg':u,
            'model_at_phase_1e15kg':instant,'model_20d_1e15kg':centered,'model_annual_peak_1e15kg':float(inventory[peak]),'model_annual_peak_Ls':float(ls[peak]),
            'outside_reported_envelope_at_both_operators':min(abs(instant-target),abs(centered-target))>u})
    ctl={'HEND_mass_matched_latitudes':exp_mass,'commit':'c807b0526cbd867cb17c5dafe9d27a88cbe73c31','belt_center_lat_deg':2.5,'belt_mean_MOLA_m':z,'sensor_MOLA_m':z_sensor,'scale_height_range_m':[float(h.min()),float(h.max())],'CO2_balance_residual_kg_m2':ref['massClosureKgM2'],'cumulative_relative_energy_residual':ref['energyCumulativeRelative'],'GRS_model_hemisphere_1e15kg_at_337p5_N_and_142p5_S':[grn,grs],'GRS_published':obs['GRS'],'HEND_50_60S_replay':hend,'mass_scope':'GRS model hemisphere and retrieval masks are not identical; closeness not a pass. HEND latitude match, approximate 20-Earth-day window; 12% is the generous project comparison, not a local confidence interval.'}
    return series,ctl
def csv_bytes(a):
    s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(['Ls_center_deg','station_dynamic_Pa','station_fixed_Pa','altitude_only_control_Pa','belt_pressure_Pa','belt_air_K'])
    for row in a:w.writerow([format(float(v),'.10f') for v in row])
    return s.getvalue().encode()
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repository',type=Path);p.add_argument('out',type=Path);args=p.parse_args()
    a,c=build(args.repository);args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'prediction.csv').write_bytes(csv_bytes(a));(args.out/'mass-controls.json').write_text(json.dumps(c,indent=2,allow_nan=False)+'\n')
