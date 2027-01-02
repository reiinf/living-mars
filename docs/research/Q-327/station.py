#!/usr/bin/env python3
"""One-shot Q327 screen. Input: Lange et al., Harvard Dataverse V2.0, Data_Fig4_Pcor.txt ONLY.
No autonomous download. --sha256 pins the product bytes verified against their authoritative source receipt.
"""
import argparse, csv, hashlib, io, json
from pathlib import Path
import numpy as np
class CoverageError(ValueError): pass
def load_table(blob):
    # The published derived table has three columns: Ls [deg], corrected diurnally averaged
    # pressure [Pa], published 3-sigma error [Pa]. The file carries no raw LT/QC flags.
    rows=[]
    for line in blob.decode('utf-8-sig').splitlines():
        s=line.strip()
        if not s or s.startswith(('#','%')): continue
        a=s.replace(',',' ').split()
        try: v=[float(x) for x in a]
        except ValueError:
            if not rows and 'ls' in s.lower() and ('pa' in s.lower() or 'press' in s.lower()): continue
            raise ValueError('unrecognized source format: do not infer missing columns')
        if len(v)!=3: raise ValueError('three author-defined columns required')
        rows.append(v)
    if not rows: raise CoverageError('no rows')
    return np.asarray(rows)
def my35_rows(t):
    if t.ndim!=2 or t.shape[1]!=3 or not np.isfinite(t[:,0]).all(): raise ValueError('invalid solar longitude')
    ls=t[:,0]%360; d=np.diff(ls)
    if not 280<=ls[0]<=330 or ls[-1]>90: raise CoverageError('expected documented sequence from MY34 Ls~304 to early MY36')
    wraps=np.flatnonzero(d < -180)+1
    if len(wraps)!=2 or np.any((d < -1e-8)&(d>=-180)) or np.any(d>180):
        raise CoverageError('year boundaries ambiguous or chronology nonmonotone; do not sort seasons into a year')
    i,j=map(int,wraps); sl=t[i:j]; phase=ls[i:j]
    valid=np.isfinite(sl[:,1:]).all(axis=1)&(sl[:,1]>0)&(sl[:,2]>0)
    return phase[valid],sl[valid,1],sl[valid,2],{'input_rows':len(t),'MY35_rows_before_validity':j-i,'excluded_nonpositive_or_missing':int((~valid).sum()),'start_end_row_zero_based_half_open':[i,j]}
def extract(t,pred):
    ls,p,sig,meta=my35_rows(t)
    if pred.shape!=(360,6) or not np.array_equal(pred[:,0],np.arange(.5,360)): raise ValueError('prediction grid mismatch')
    one={}
    for k in range(360):
        m=(ls>=k)&(ls<k+1); x=ls[m]; pp=p[m]; e=np.maximum(6.9,sig[m])
        if len(x)<3 or np.max(np.diff(np.r_[k,x,k+1]))>.5+1e-12:continue
        one[k]=(np.median(pp),np.median(pp-e),np.median(pp+e))
    ids=[]; o=[]; curves=[]; coords=[]
    for k in range(36):
        cells=[i for i in range(10*k,10*k+10) if i in one]
        if len(cells)<8: continue
        ids.append(k); coords.append(cells); o.append(np.mean([one[i] for i in cells],axis=0));curves.append(np.mean(pred[cells,1:4],axis=0))
    missing=set(range(36))-set(ids)
    if len(ids)<30 or any(all((j+k)%36 in missing for k in range(3)) for j in range(36)):
        raise CoverageError('less than 30/36 bins or three consecutive missing bins, including wrap')
    ylo=np.array(o)[:,1]
    if np.min(ylo)<=0:raise ValueError('pressure envelope reaches zero')
    return np.array(ids),np.array(o),np.array(curves),coords,meta
def corr(a,b):return float(np.corrcoef(a,b)[0,1])
def cdist(a,b):return abs((a-b+180)%360-180)
def rms(a):return float(np.sqrt(np.mean(a*a)))
def score(ids,ob,p,b):
    # b is a secondary altitude-only null; denominators depend only on common bins.
    raw,lo,hi=ob.T
    y=raw/raw.mean(); ylo=lo/hi.mean(); yhi=hi/lo.mean(); m=p/p.mean(); z=b/b.mean(); flat=np.ones(len(y))
    if np.ptp(raw)<=1e-12 or min(np.ptp(p),raw.mean()-np.max(hi-lo)/2)<=0:raise CoverageError('no resolved target or invalid comparison')
    obsmin=int(ids[np.argmin(raw)]); modmin=int(ids[np.argmin(m)])
    if not all((j+d)%36 in ids for j in (obsmin,modmin) for d in (-1,1)):raise CoverageError('selected minimum unbracketed')
    def edge(c):
        delta=m-c;base=np.mean(c*c-m*m)
        lows=np.where(delta>=0,ylo,yhi); highs=np.where(delta>=0,yhi,ylo)
        return [float(base+2*np.mean(delta*lows)),float(base+2*np.mean(delta*highs))]
    # All compatible measurement vectors in the componentwise envelope, NO division by sqrt(N).
    # If e has per-bin magnitude <= eps then ||center(e)|| <= ||eps||. Bound rotation of centered observations.
    r=corr(m,y); eps=np.maximum(raw-lo,hi-raw); rel=np.linalg.norm(eps)/np.linalg.norm(raw-raw.mean())
    angle=np.pi if rel>=1 else np.arcsin(rel); theta=np.arccos(np.clip(r,-1,1))
    rinterval=[float(np.cos(min(np.pi,theta+angle))),float(np.cos(max(0.,theta-angle)))]
    dl=max(0.,float(lo.max()-hi.min()))/hi.mean();du=float(hi.max()-lo.min())/lo.mean();pm=float(np.ptp(m))
    rgap=[max(0.,dl-pm,pm-du),max(abs(dl-pm),abs(du-pm))]
    possible_min=ids[lo<=hi.min()];ph=cdist(10*modmin+5,10*possible_min+5)
    outcomes= {'vs_flat_mse_reduction':edge(flat),'vs_altitude_null_mse_reduction':edge(z),'corr':rinterval,
               'abs_range_error':[float(v) for v in rgap],'minimum_phase_error_deg':[int(ph.min()),int(ph.max())]}
    bounds=[(outcomes['vs_flat_mse_reduction'],0,True,True),(outcomes['vs_altitude_null_mse_reduction'],0,True,True),(rinterval,.85,True,False),(rgap,.06,False,False),(outcomes['minimum_phase_error_deg'],15,False,False)]
    def test(value,threshold,increase,strict):
        if increase:return value>threshold if strict else value>=threshold
        return value<threshold if strict else value<=threshold
    robustpass=all(test(lo if up else hi,t,up,strict) for (lo,hi),t,up,strict in bounds)
    robustfail=any(not test(hi if up else lo,t,up,strict) for (lo,hi),t,up,strict in bounds)
    r0=rms(y-flat); rr=rms(y-m);r1=rms(y-z);ph0=int(cdist(10*modmin+5,10*obsmin+5));nominal=rr<r0 and rr<r1 and r>=.85 and ph0<=15 and abs(pm-np.ptp(y))<=.06
    return {'status_with_published_error_envelope':'pass' if robustpass else 'fail' if robustfail else 'unresolved','nominal_pass':bool(nominal),
        'n_bins':len(ids),'observed_mean_Pa_angular_support':float(raw.mean()),'predicted_mean_Pa_angular_support':float(p.mean()),'raw_bias_Pa_not_acceptance':float((p-raw).mean()),'normalized_RMSE':rr,'flat_RMSE':r0,'altitude_only_RMSE':r1,
        'corr':r,'observed_range_pct':float(100*np.ptp(y)),'predicted_range_pct':100*pm,'possible_observed_range_pct':[100*float(dl),100*float(du)],'observed_min_Ls':10*obsmin+5,'predicted_min_Ls':10*modmin+5,'phase_err_deg':ph0,'criterion_intervals':outcomes}
def evaluate_reduced(ids,obs,model,cells,meta,object_name):
    scores={}
    for label,i in (('dynamic_height',0),('fixed_height',1)):
        scores[label]=score(ids,obs,model[:,i],model[:,2] if i==0 else np.ones(len(ids)))
    statuses=[s['status_with_published_error_envelope'] for s in scores.values()]
    decision='retain_for_independent_station_operator_work' if statuses==['pass','pass'] else 'stop_tuning_this_candidate_for_site' if statuses==['fail','fail'] else 'unresolved_transfer_or_measurement_error'
    return {'object':object_name,
            'model_decision':'canonical IX remains unchanged regardless of this result','decision':decision,'population':meta,
            'covered_1deg_cells_by_bin':cells,'centers_10deg':[int(10*x+5) for x in ids],'scores':scores}
def evaluate(t,pred):
    return evaluate_reduced(*extract(t,pred),'Lange corrected diurnally averaged pressure; not a new raw telemetry reduction')
def leino(sol,ls,pressure,pred):
    """Fixed fallback: explicitly identified measured InSight MY35, one author sol mean/row, pressure in Pa.
    Reader must verify original release, headers, units, MY and independence from MCD. Missing or unidentified = no test.
    """
    s=np.asarray(sol);ls=np.asarray(ls,dtype=float);p=np.asarray(pressure,dtype=float)
    if s.ndim!=1 or not (s.shape==ls.shape==p.shape) or len(s)<3 or not (np.unique(s).size==len(s)):
        raise ValueError('one row per independent sol or identified equivalent daily sample required')
    if not np.all(np.isfinite(ls)) or np.any(ls<0) or np.any(ls>=360) or not np.all(np.diff(ls)>0):
        raise ValueError('MY35 chronological one-cycle longitude in [0,360) required')
    f=np.isfinite(p)&(p>0);ls=ls[f];p=p[f]
    sampled=np.column_stack([np.interp(ls,pred[:,0],col,period=360) for col in pred[:,1:4].T])
    ids=[];obs=[];model=[];cells=[]
    for k in range(36):
        mask=(ls>=k*10)&(ls<k*10+10)
        if mask.sum()<10:continue
        pos=np.floor(ls[mask]).astype(int);valid=np.unique(pos)
        if len(valid)<8:continue
        pp=p[mask];vv=sampled[mask]
        # Each present angular subcell and each 10-degree bin contributes once.
        val=np.mean([np.median(pp[pos==i]) for i in valid])
        curve=np.mean([np.median(vv[pos==i],axis=0) for i in valid],axis=0)
        ids.append(k);obs.append([val,val-24.,val+24.]);model.append(curve);cells.append([int(j) for j in valid])
    miss=set(range(36))-set(ids)
    if len(ids)<30 or any(all((j+k)%36 in miss for k in range(3)) for j in range(36)):raise CoverageError('insufficient MY35 published sol coverage')
    if np.min(np.array(obs)[:,1])<=0:raise ValueError('nonpositive uncertainty envelope')
    return evaluate_reduced(np.array(ids),np.array(obs),np.array(model),cells,{'MY35_source_rows':len(s),'positive_pressure_rows':len(p),'tolerance':'±24 Pa systematic stress, not a sensor confidence interval'},'Leino published APSS MY35 diurnal pressure, calibration not established as Lange')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('author_table',type=Path);a.add_argument('--sha256',required=True);a.add_argument('--prediction',type=Path,default=Path(__file__).with_name('prediction.csv'));args=a.parse_args()
    blob=args.author_table.read_bytes(); real=hashlib.sha256(blob).hexdigest()
    if real!=args.sha256: raise SystemExit('author file hash mismatch')
    p=np.loadtxt(args.prediction,delimiter=',',skiprows=1)
    try: result=evaluate(load_table(blob),p)
    except CoverageError as e:result={'decision':'insufficient data','reason':str(e)}
    print(json.dumps({'product':'10.7910/DVN/RUWICY V2.0 / Data_Fig4_Pcor.txt','sha256':real,**result},indent=2,allow_nan=False))
