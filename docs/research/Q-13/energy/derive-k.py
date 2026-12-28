#!/usr/bin/env python3
"""Derived low-resolution k table only; original HITRAN lines and partition tables never redistributed.
Inputs: validated .par 400-1800 cm-1 isotopes IDs 7,8,9,10 and q7.txt..q10.txt from official site.
CLI: python3 derive-k.py /tmp/q13-full.par /tmp/q13- /path/to/opacity.json
Requires numpy/scipy. Computes Voigt sample cross sections and fixed reference rank nodes.
"""
import json,sys,hashlib,time
from pathlib import Path
import numpy as np
from scipy.special import voigt_profile
from numpy.polynomial.legendre import leggauss
P=[.2,.6,1.5,3.2,6.36,20,60,120,200]
TT=[120,160,200,240,280,320]
# Edges include explicit dust/cloud band boundaries, 15um detailed region; transparent uncovered tails kept.
edges=[0,50,100,200,300,400,450,500,525,550,575,600,625,650,675,700,725,750,775,800,862.0689655172414,869.5652173913044,900,950,1000,1050,1100,1150,1200,1250,1300,1400,1500,1650,1800,2000]
nodes,WG=leggauss(8); gs=(nodes+1)/2; WG=WG/2
NA=6.02214076e23; C2=1.438776877; AMU=1.66053906660e-27; KC=1.380649e-23; CL=299792458.; masses=[43.98983,44.99318,45.99408,44.99405]
path=Path(sys.argv[1]);prefix=sys.argv[2];out=Path(sys.argv[3])
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw=path.read_text().splitlines();expected=[' 21',' 22',' 23',' 24']
assert len(raw)>100000 and all(len(l)==160 and l[:3] in expected for l in raw)
cols=np.array([[float(l[3:15]),float(l[15:25]),float(l[35:40]),float(l[40:45]),float(l[45:55]),float(l[55:59]),float(l[59:67]),int(l[2])-1] for l in raw])
assert cols[0,0]<400.1 and cols[-1,0]>1799.9
assert np.min(cols[:,4])>=0
# Fourier-free direct sample at each true line center; no assumed continuum or CIA.
qdata=[np.loadtxt(prefix+'q'+str(i)+'.txt') for i in [7,8,9,10]]
temps=[q[:,0] for q in qdata]
def partition(T):return np.array([np.interp(T,q[:,0],q[:,1]) for q in qdata])
v,ss,ga,gs0,ee,ex,shift,isot=cols.T;ii=isot.astype(int)
grids={}
def opacity(T,p,step=.01,wing=25.,mix=.95):
    grid=np.arange(400.+step/2.,1800.,step)
    isot=ii
    Q=partition(296)/partition(T)
    st=ss*Q[isot]*np.exp(-C2*ee*(1/T-1/296))*(-np.expm1(-C2*v/T))/(-np.expm1(-C2*v/296))
    # Threshold bound: omitted integrated cross section, transparent missing weak lines recorded.
    mask=st>=1e-29
    # pressure line shift is air shift only (not inferred CO2-self shift); neglect for Mars dominant CO2.
    # Sensitivity to weak pressure shift small versus uncertainty in the dry far wings.
    gam=(ga*(1-mix)+gs0*mix)*(p/1013.25)*(296/T)**ex
    sig=v*np.sqrt(KC*T/(AMU*np.array(masses)[isot]))/CL
    sigma=np.zeros_like(grid)
    # Adaptive wing cutoff threshold: per-line absorption at thick-column path falls below declared
    # tail threshold; never extend wings beyond 25 cm-1. Retain at least 0.18 cm-1 around weak cores.
    Nmax=1e25
    radii=np.maximum(.18,np.minimum(wing,np.sqrt(st*gam*Nmax/np.pi/2e-6)))
    for c,S,a,g,r in zip(v[mask],st[mask],sig[mask],gam[mask],radii[mask]):
        lo=max(0,int(np.ceil((c-r-grid[0])/step))); hi=min(len(grid),int(np.floor((c+r-grid[0])/step))+1)
        if hi>lo:sigma[lo:hi]+=S*voigt_profile(grid[lo:hi]-c,a,g)
    return grid,sigma,float(np.sum(st[~mask]))
t0=time.time();refx,ref,_=opacity(200,3.2)
# fixed correlated rank by reference state; 8 Gauss-Legendre quantile representatives per gas band.
bandrows=[]; idx=[]
for lo,hi in zip(edges,edges[1:]):
    i=np.where((refx>=lo)&(refx<hi))[0]
    if len(i):
        sort=i[np.argsort(ref[i],kind='stable')]; sel=sort[np.minimum(len(sort)-1,(gs*len(sort)).astype(int))]; idx.extend(sel.tolist())
        bandrows.append(dict(lo=lo,hi=hi,n=len(sel),w=WG.tolist(),nu=refx[sel].tolist()))
    else:bandrows.append(dict(lo=lo,hi=hi,n=1,w=[1],nu=[(lo+hi)/2]))
idx=np.array(idx)
table=[];omits=[]
for T in TT:
 row=[]
 for p in P:
    x,k,omit=opacity(T,p);row.append(np.log10(np.maximum(k[idx],1e-40)).round(8).tolist());omits.append(omit)
 table.append(row);print('T',T,'seconds',round(time.time()-t0,1),file=sys.stderr,flush=True)
# Internal independent numerical hold-out: evaluate actual full line sampling not used for nodes/table grid.
def loginterp(T,p):
    it=np.searchsorted(TT,T)-1;ip=np.searchsorted(P,p)-1
    it=max(0,min(it,len(TT)-2));ip=max(0,min(ip,len(P)-2));ft=(T-TT[it])/(TT[it+1]-TT[it]);fp=np.log(p/P[ip])/np.log(P[ip+1]/P[ip])
    a=np.array(table);return (1-ft)*((1-fp)*a[it,ip]+fp*a[it,ip+1])+ft*((1-fp)*a[it+1,ip]+fp*a[it+1,ip+1])
def btrans(T,p,N,step,wing=25):
    x,k,_=opacity(T,p,step,wing)
    aa=[];bb=[];i=0
    q=10**loginterp(T,p)
    for r in bandrows:
        j=(x>=r['lo'])&(x<r['hi'])
        if np.any(j):
            aa.append(float(np.mean(np.exp(-1.66*N*k[j]))))
            bb.append(float(np.sum(np.array(r['w'])*np.exp(-1.66*N*q[i:i+r['n']]))));i+=r['n']
        else:aa.append(1.);bb.append(1.)
    return aa,bb
held=[]
for T,p,N in [(185,2.4,1.05e23),(245,74.5,3.2e24)]:
 aa,bb=btrans(T,p,N,.005);coarse,_=btrans(T,p,N,.01);wing10,_=btrans(T,p,N,.01,wing=10)
 held.append(dict(T=T,pMbar=p,N=N,lineResolutionFine=.005,line=aa,k=bb,gridMaxAbs=float(max(abs(x-y) for x,y in zip(aa,coarse))),cutoff10MaxAbs=float(max(abs(x-y) for x,y in zip(coarse,wing10))),kMaxAbs=float(max(abs(x-y) for x,y in zip(aa,bb)))))
meta=dict(source='HITRANonline, current line-by-line edition 2024 metadata, retrieved Dec 28 2026 UTC',query='https://hitran.org/lbl/api?numin=400&numax=1800&iso_ids_list=7,8,9,10',sha256=sha(path),lineCount=len(raw),partitionHashes={str(i):sha(prefix+'q'+str(i)+'.txt') for i in [7,8,9,10]},spectralStepCm=.01,wingCutoffCm=25,mixSelf=.95,pressureShift='neglected self shift; air shift not applied to pure CO2',thresholdS=1e-29,maxOmittedIntegratedStrength=max(omits),notes='Derived finite spectral k quantiles only; not raw spectroscopic database. Voigt, no line mixing/CIA, no pressure or T extrapolation. Outside 400–1800 CO2 treated transparent diagnostic. Fixed reference rank T200/P3.2; no fit to observations.')
doc=dict(meta=meta,temperatureK=TT,pressureMbar=P,bands=bandrows,logCrossSectionCm2=table,holdout=held)
out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
print('elapsed',time.time()-t0, 'size',out.stat().st_size,file=sys.stderr)
