#!/usr/bin/env python3
"""Offline scientific audit of CO2/NaCl partitioning, conditional on water, chemistry and pressure.
`python3 audit.py --check` from any cwd; `python3 audit.py --write` rebuilds audit-output.json next to this file.
Pure Python, never read or write world/site data. No fitted input from other laboratories or site IX.
"""
from bisect import bisect_right
from collections import defaultdict
from itertools import product
import argparse, json, math, statistics as st
from pathlib import Path
D=Path(__file__).resolve().parent
T_ANCHORS=(0,10,20,30,40,50); M_ANCHORS=(0,1,3)
MOLAR_MASS_NACL_G=58.44277
ATM_MBAR=1013.25

def nacl_molal(g_per_kg_solution):
    if not 0<=g_per_kg_solution<1000:raise ValueError('NaCl must be g/kg total solution between 0 and 1000, exclusive upper')
    return g_per_kg_solution/MOLAR_MASS_NACL_G/(1-g_per_kg_solution/1000)

def bounds(x, xs):
    i=max(0,min(len(xs)-2,bisect_right(xs,x)-1));return xs[i],xs[i+1],(x-xs[i])/(xs[i+1]-xs[i])

def science_anchor_map(rows):
    kept=defaultdict(list)
    for t,m,series,flag,k100 in rows:
        if not flag and t in T_ANCHORS and m in M_ANCHORS:kept[t,m].append(k100/100)
    if set(kept)!=set(product(T_ANCHORS,M_ANCHORS)): raise ValueError('Unpopulated training node')
    return {pair:st.mean(ks) for pair,ks in kept.items()}

def ks(t,m,grid,challenge=False):
    """Log-bilinear interpolation on observations, not the paper's all-data fit. No implicit clamping.
    `challenge` deliberately extrapolates only in the falsification experiment; do not use in simulation.
    """
    if m<0 or (not challenge and (not T_ANCHORS[0]<=t<=T_ANCHORS[-1] or not M_ANCHORS[0]<=m<=M_ANCHORS[-1])):return None
    t0,t1,a=bounds(t,T_ANCHORS);m0,m1,b=bounds(m,M_ANCHORS)
    def line(s):return (1-a)*math.log(grid[t0,s])+a*math.log(grid[t1,s])
    return math.exp((1-b)*line(m0)+b*line(m1))

def score(rows):
    # Each row=(observed K*, predicted K*) in identical units. No observation used as a model input.
    delta=[100*(pred/obs-1) for obs,pred in rows];return {'n':len(delta),'mean_signed_pct':round(st.mean(delta),5),'median_abs_pct':round(st.median(map(abs,delta)),5),'max_abs_pct':round(max(map(abs,delta)),5)}

def run(j):
    hs=j['harned1943_rows'];grid=science_anchor_map(hs);other=defaultdict(list)
    for t,m,series,flag,k100 in hs:
        if (t,m) not in grid and not flag:other[t,m].append(k100/100)
    assert len(grid)==18 and len(other)==48
    def compare(observations):
        obs=[(v,ks(t,m,grid)) for t,m,v in observations];null=[(v,ks(t,0,grid)) for t,m,v in observations];return {'interpolated':score(obs),'freshwater_only':score(null)}
    internal=compare([(t,m,st.mean(ys)) for (t,m),ys in other.items()]);he=j['he_morse1993_rows'];eligible=[];by_t=defaultdict(list);outside=0
    for T,p100,rho,mmol,m,gamma in he:
        t=round(T-273.15,8);p=p100/100;v=mmol/1000/p
        if ks(t,m,grid) is None:outside+=1;continue
        eligible.append((t,m,v));by_t[t].append((t,m,v))
    assert outside==19 and len(eligible)==12
    cold=j['bailey2018_rows'];groups=defaultdict(list)
    for t,s,pmicro,ta,dic,ph,k in cold:groups[t,s].append((pmicro,ta,dic,k))
    coldresults=[]
    for (t,s),r in sorted(groups.items()):
        m=nacl_molal(s);v=[q[3] for q in r];p=[q[0] for q in r];est=ks(t,m,grid,challenge=True);mean=st.mean(v)
        coldresults.append(dict(T_C=t,NaCl_solution_g_per_kg=s,NaCl_molal=round(m,6),n=len(v),pCO2_microatm_min_max=[min(p),max(p)],Kstar_measured_mean=round(mean,7),Kstar_measured_sample_sd=round(st.stdev(v),7) if len(v)>1 else None,warm_grid_prediction=round(est,7),relative_warm_minus_measured_pct=round(100*(est/mean-1),4),within_warm_temperature_salinity_domain=ks(t,m,grid) is not None))
    # Prove held-out scores cannot affect learned constants, even if greatly distorted.
    corrupted=[[t,m,f,s,k*(1 if (t,m) in grid else 7)] for t,m,f,s,k in hs]
    assert science_anchor_map(corrupted)==grid and ks(-1,1,grid) is None and ks(30,3.01,grid) is None and min(ks(25,m,grid)-ks(25,m+0.1,grid) for m in (0,1,2))>0
    return {'units':'K*=mol neutral CO2/(kg water * atm CO2 partial pressure); salt is mol NaCl/kg water unless source states g/kg solution', 'method':'18 geometrically preselected nonstar Harned grid means; only these fit log-bilinear interpolation, same-node repeats not independent. Internal score: 48 remaining cell means (same paper). Separate 1993 and 2018 laboratories never used to fit.', 'warm_training_nodes_Kstar':[[t,m,round(v,8)] for (t,m),v in sorted(grid.items())], 'harned1943':{'rows_including_repeated_series':len(hs),'source_stars':sum(r[3] for r in hs),'unique_cells':len(grid)+len(other),'withheld_cells':internal},'he_morse1993':{'rows':len(he),'inside_model_T_salt_range':compare(eligible),'outside_T_or_salt_range_no_prediction':outside,'by_C':{str(t):dict(CO2_partial_atm={0:.966,25:.039,50:.854}[t],**compare(o)) for t,o in by_t.items()},'CO2_partial_to_total':'0.1032 MPa total per catalogue; per-row pressure explicitly CO2 partial; different p and T are confounded'},'bailey2018':{'rows':len(cold),'notes':'24 ice-free subzero observations in seven T-salt conditions + one independent warm method check; rows within a condition not independent climate points. Cold comparisons intentionally extrapolated for falsification, never applied.', 'grouped':coldresults}}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--check',action='store_true');g.add_argument('--write',action='store_true');a=p.parse_args();obj=run(json.loads((D/'observations.json').read_text()));data=json.dumps(obj,indent=2,ensure_ascii=False)+'\n';out=D/'audit-output.json'
    if a.write:out.write_text(data)
    else:
        if data!=out.read_text():raise SystemExit('Mismatch: audit-output.json')
        print('Q24 sources: verified 109 + 31 + 25 records; 18/48 training/held-out cells and 12 external observations within warm T/salt support.')
