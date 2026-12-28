#!/usr/bin/env python3
"""Independent pressure-coordinate oracle for finite Q19 phase/transport step.
Checks implementation against source formulas without observations or tuning.
"""
import argparse,json,math,random,subprocess,hashlib
from pathlib import Path
R=8.31446261815324;MW=.01801528;MD=.04334;G=3.71;LV=2.834e6;TR=200.;CPV=1850.;CPI=1600.;CPA=1600.
MATS={'J97':(100000.,15.7e-9,2573.9,.48),'ZQ97':(17000.,7.54e-9,2697.2,.4734)}
def sat(T):return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T) if 110<=T<=273.16 else None
def pof(P,W,D):return P*W/(W+MW/MD*D)
def mass(P,p,D):return MW/MD*D*p/(P-p)
def q(mat,p,T):
    A,K,E,n=MATS[mat];s=sat(T);return A*2.84e-7*min(1,K*min(p,10,s if s is not None else p)*math.exp(E/T))**n

def init(b,o):
    P,T,p,Ts=[b[x]for x in ('P','air','p','skin')];H=o['height'];D=(P-p)*MD*H/(R*T);W=p*MW*H/(R*T);Dmax=(P-p)/G
    if D>=Dmax or W>o['capGas']:return None
    Dbase=max(0,min(D*o['ratio'],Dmax-D,max(0,o['capGas']-W)*D/W));B=Dbase*W/D;Db=Dbase/o['contrast']
    if D+Db>Dmax*(1+1e-12):return None
    mdry=o['dryDepth']*o['dryDensity'];S=0 if o['opening']=='dry' else mdry*q(o['mat'],p,Ts)
    return dict(P=P,air=T,skin=Ts,D=D,Db=Db,W=W,B=B,S=S,F=0.,mDry=mdry,mat=o['mat'])

def enth(s):
    E=MATS[s['mat']][2]*R/MW
    return (s['W']+s['B'])*(LV+CPV*(s['air']-TR))+s['S']*(LV-E+CPA*(s['skin']-TR))+s['F']*CPI*(s['skin']-TR)
def step(s,b,dt,o):
    P,T,Ts=b['P'],b['air'],b['skin'];before=s.copy();Hads=R*MATS[s['mat']][2]/MW
    W,B,S,F=[s[x]for x in ('W','B','S','F')];D=s['D'];Db=s['Db']
    trans=0.
    if o['transport'] and Db>0:
        tau=o['tauMix'];wi=b.get('wind');fetch=o.get('fetch')
        if fetch and wi is not None:tau=fetch/wi if wi>0 else math.inf
        f=1 if tau==0 else -math.expm1(-dt/tau)
        # Exact two-parcel concentration difference decays with tau.
        trans=f*(D*B-Db*W)/(D+Db);W+=trans;B-=trans
    total=W+S+(F if o['frost'] else 0.)
    a=(1 if o['tauAds']==0 else -math.expm1(-dt/o['tauAds'])) if o['sorb'] else 0.
    calc=lambda p:(1-a)*S+a*s['mDry']*q(s['mat'],p,Ts)
    cap=pof(P,total,D)
    lo=0.;hi=cap
    for _ in range(90):
        mid=(lo+hi)/2
        if mass(P,mid,D)+calc(mid)>total:hi=mid
        else:lo=mid
    p=(lo+hi)/2
    ice=sat(Ts)
    if o['frost'] and ice is not None:p=min(p,ice)
    NEW_S=calc(p);NEW_W=mass(P,p,D)
    NEW_F=max(0,total-NEW_S-NEW_W) if o['frost'] else F
    # At zero frost exact remaining mass by subtraction.
    NEW_W=W+S+F-NEW_S-NEW_F
    s.update(P=P,air=T,skin=Ts,W=NEW_W,S=NEW_S,F=NEW_F,B=B)
    dS=NEW_S-S;dF=NEW_F-F;dH=enth(s)-enth(before)
    return {'p':pof(P,NEW_W,D),'dS':dS,'dF':dF,'dTrans':trans,'latentF':LV*dF,'latentS':Hads*dS,'dH':dH,'massResidual':sum(s[n]for n in ('W','B','S','F'))-sum(before[n] for n in ('W','B','S','F'))}

def fixture():
    # Deterministic physically broad synthetic states, no observed trace reused.
    r=random.Random(1919);out=[]
    for i in range(60):
        h=[2,10,100,500,1000][i%5];mode=i%5;mat=['J97','ZQ97'][i%2]
        b={'P':r.uniform(550,950),'air':r.uniform(170,250),'skin':r.uniform(153,265),'p':r.uniform(.005,.5)}
        opt={'height':h,'ratio':[1,10][i%2],'capGas':[.001,.01,.04][i%3],'contrast':[.3,1,3][(i//2)%3],'dryDepth':[.001,.01,.05][(i//3)%3],'dryDensity':1500,'mat':mat,'opening':'dry' if i%7==0 else 'eq','transport':mode!=0,'frost':mode in [2,4],'sorb':mode in [3,4],'tauAds':[0,500,2000,10000][i%4],'tauMix':[1800,10800,43200][i%3],'fetch':[None,100.,1000.][i%3]}
        steps=[]
        for j in range(12):
            v={'P':b['P']*(1+r.uniform(-.015,.015)),'air':r.uniform(165,260),'skin':r.uniform(145,271),'wind':None if j%5==0 else r.uniform(0,20)};steps.append({'at':v,'dt':[60,300,1200][j%3]})
        out.append({'id':i,'opening':b,'options':opt,'steps':steps})
    return out

def run(model):
    F=fixture();js='''import fs from 'node:fs'; import {init,step} from 'PLACEHOLDER'; let inp=JSON.parse(fs.readFileSync(0,'utf-8'));const out=inp.map(r=>{const s=init(r.opening,r.options);if(!s)return null;return {opening:{...s},steps:r.steps.map(x=>{const a=step(s,x.at,x.dt,r.options);return {...a,state:{...s}};})};});console.log(JSON.stringify(out));'''.replace('PLACEHOLDER',model.resolve().as_uri())
    proc=subprocess.run(['node','--input-type=module','-e',js],input=json.dumps(F),text=True,capture_output=True,check=True);N=json.loads(proc.stdout);checked=0;skips=0;maxerr={}; maxM=0.;maxE=0.
    def chk(k,a,b,tol):
        err=abs(a-b);maxerr[k]=max(maxerr.get(k,0),err);assert err<tol,(k,a,b,err)
    for r,n in zip(F,N):
        s=init(r['opening'],r['options'])
        if s is None:assert n is None;skips+=1;continue
        assert n is not None
        for k in ['D','Db','W','B','S','F','mDry']:chk('opening_'+k,s[k],n['opening'][k],1e-10)
        for x,y in zip(r['steps'],n['steps']):
            z=step(s,x['at'],x['dt'],r['options']);checked+=1
            for k in ['p','dS','dF','dTrans','latentF','latentS','dH','massResidual']:chk(k,z[k],y[k],1e-7 if k in ['latentF','latentS','dH'] else 1e-10)
            for k in ('W','B','S','F'):chk('state_'+k,s[k],y['state'][k],1e-10)
            assert min(y['state'][k] for k in ('W','B','S','F'))>=0
            assert abs(y['energyResidual'])<1e-8 and abs(y['massResidual'])<1e-12
            maxM=max(maxM,abs(y['massResidual']));maxE=max(maxE,abs(y['energyResidual']))
    return {'sourceSHA256':hashlib.sha256(model.read_bytes()).hexdigest(),'deterministicSyntheticCases':len(F),'incompatibleOpeningGeometry':skips,'checkedSteps':checked,'maxDifferences':maxerr,'maxActualMassResidualKgM2':maxM,'maxActualEnergyResidualJm2':maxE,'method':'Independent pressure-coordinate monotone solve, exact concentration difference, heat from actual phase branch. Deliberately synthetic; does not validate field parameter values, physical parcel depth or actual heat flux.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('model',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(run(a.model),indent=2,sort_keys=True,allow_nan=False)+'\n')
