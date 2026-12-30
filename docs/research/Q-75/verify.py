"""Independent inverse and conservative transport controls for Q75."""
from pathlib import Path
import sys,importlib.util,json,hashlib
import numpy as np
from scipy.linalg import expm
from scipy.optimize import bisect
P=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q75_verify_target',P/'model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);q70=m.q70
rng=np.random.default_rng(7554);stats=dict(inverseCases=0,localMassMax=0.,gasMax=0.,phaseMassMax=0.,temperatureMax=0.,energyMax=0.,completeEnergyMax=0.,exchangeCases=0,exchangeMassEnergyRelative=0.,exchangeMatrixMax=0.,semigroupMax=0.,equilibriumMax=0.,minTransferMatrix=1.,columnSumMax=0.)
# Independent constructed equilibria with arbitrary finite local stocks and genuine empty/zero gas states.
for j in range(160):
 n=int(rng.integers(3,30));i=rng.uniform(3,18,n);gamma=1.332;C=rng.uniform(3e5,2e6,n);Ta=rng.uniform(155,225,n);newc=rng.uniform(40,200,n);newm=rng.uniform(0,200,n);newm[rng.random(n)<.4]=0;tot=newc+newm;oldc=rng.uniform(0,1,n)*tot;oldc[rng.random(n)<.15]=0;oldm=tot-oldc
 pc=m.G*(newc+i)*newc/(newc+gamma*i);T=np.asarray([bisect(lambda t:q70.log_sat(t)-np.log(x),85.,200.,xtol=1e-12) for x in pc]);T[newm==0]+=rng.uniform(1,20,int((newm==0).sum()));Un=C*(T-m.TR)+newm*q70.hs(T);U=Un-(newm-oldm)*q70.hg(Ta)
 nn,cc,mm,tt,dm,er,mr=m.local_project(U,oldc,i,oldm,Ta,C,gamma);stats['inverseCases']+=1;stats['localMassMax']=max(stats['localMassMax'],mr);stats['gasMax']=max(stats['gasMax'],float(np.max(abs(cc-newc))));stats['phaseMassMax']=max(stats['phaseMassMax'],float(np.max(abs(mm-newm))));stats['temperatureMax']=max(stats['temperatureMax'],float(np.max(abs(tt-T))));stats['energyMax']=max(stats['energyMax'],er);stats['completeEnergyMax']=max(stats['completeEnergyMax'],float(np.max(abs(nn+(cc+i)*q70.hg(Ta)-U-(oldc+i)*q70.hg(Ta)))));assert np.min(cc)>=0 and np.min(mm)>=0 and stats['gasMax']<1e-8 and stats['temperatureMax']<1e-8
# Explicit exact dry/inert cells with zero CO2 and zero frost; no artificial partial pressure.
C=np.full(3,1e6);U=C*(190-m.TR);nn,c,iT,T,dm,er,mr=m.local_project(U,np.zeros(3),np.ones(3)*10,np.zeros(3),np.ones(3)*195,C,1.3);assert np.array_equal(c,np.zeros(3)) and np.array_equal(iT,np.zeros(3)) and np.array_equal(T,np.full(3,190.));stats['exactZeroCO2']=True
try:m.local_project(np.full(2,-1e10),np.full(2,100.),np.full(2,10.),np.zeros(2),np.full(2,200.),np.full(2,1e6),1.3);raise AssertionError('depletion guard not applied')
except ValueError:stats['depletionFailsClosed']=True
# Independent matrix exponential of reversible FV generator, no use of target recurrence.
F=q70.forcing(36,1374);grid=F['grid'];W=np.asarray([v['w'] for v in grid]);pf=np.asarray([v['pFactor'] for v in grid]);A=W*pf
for kappa in (0.,1e5,1e6,1e7,1e8,1e10):
 M=m.Exchange(grid,kappa)
 for dt in (100.,43200.,86400.):
  P0=M.matrix(dt);P1=expm(M.L*dt);P2=M.matrix(dt/2)@M.matrix(dt/2);stats['exchangeCases']+=1;stats['exchangeMatrixMax']=max(stats['exchangeMatrixMax'],float(np.max(abs(P0-P1))));stats['semigroupMax']=max(stats['semigroupMax'],float(np.max(abs(P0-P2))));stats['equilibriumMax']=max(stats['equilibriumMax'],float(np.max(abs(P0@A-A))));stats['minTransferMatrix']=min(stats['minTransferMatrix'],float(P0.min()));stats['columnSumMax']=max(stats['columnSumMax'],float(np.max(abs(P0.sum(axis=0)-1))))
  c=rng.uniform(0,200,len(W));i=rng.uniform(0,20,len(W));c[rng.random(len(W))<.2]=0;i[rng.random(len(W))<.2]=0;Ta=rng.uniform(90,350,len(W));E=(c+i)*q70.hg(Ta);cn,ii,ee,err=M.transfer(c,i,E,dt);scale=np.maximum(1,np.array([W@abs(c),W@abs(i),W@abs(E)]));delta=np.array([W@(cn-c),W@(ii-i),W@(ee-E)]);stats['exchangeMassEnergyRelative']=max(stats['exchangeMassEnergyRelative'],float(np.max(abs(delta)/scale)),err);assert np.min(cn)>=0 and np.min(ii)>=0 and stats['exchangeMassEnergyRelative']<1e-12
# Two-cell analytic diffusion generated independently; positive energy transfer at fixed mass mixing.
grid2=[dict(w=.5,pFactor=1.,u=-1.,v=0.),dict(w=.5,pFactor=1.,u=0.,v=1.)];X=m.Exchange(grid2,1e7);dt=86400.;M=X.matrix(dt);rate=2e7/m.R**2;ex=.5*np.array([[1+np.exp(-rate*dt),1-np.exp(-rate*dt)],[1-np.exp(-rate*dt),1+np.exp(-rate*dt)]])
# Here K=kappa/(2R²); 1/a_i+1/a_j=4 so decay rate=2κ/R².
stats['twoCellAnalyticMax']=float(np.max(abs(M-ex)));assert stats['twoCellAnalyticMax']<1e-12
assert stats['exchangeMatrixMax']<5e-12 and stats['semigroupMax']<5e-12 and stats['columnSumMax']<1e-12
stats['sourceSha']=hashlib.sha256((P/'model.py').read_bytes()).hexdigest();(P/'verification.json').write_text(json.dumps(stats,indent=2,allow_nan=False));print(json.dumps(stats,indent=2))
