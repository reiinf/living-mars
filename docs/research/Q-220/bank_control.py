"""Crossed frozen actual phase banks for dominant Q212 seed 895, no added heat or water."""
import sys,math,json,time,importlib.util
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,p):
    sp=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
X=load('q220_q206',D/'Q-206/run.py')
fast=load('q220_fast',D/'Q-212/phase_fast.py')
Q=D/'Q-212';c,l=74,1;seed=895
def read(n):
    j=json.load(open(Q/f'lsoda-full-{n}.json'));a=np.concatenate([np.load(Q/f)['rows']for f in j['files']]);return j,a
def get():
    j,a=read('coarse-first'); x=X.T.detail('coarse-first'); act=X.T.recover('coarse-first');b=act['q'];pp=X.pressure(b)
    k,r=read('refined-first'); xx=X.T.detail('refined-first'); ac=X.T.recover('refined-first');d=ac['q'];pd=X.pressure(d)
    f,t=read('refined-last'); xr=X.T.detail('refined-last'); ar=X.T.recover('refined-last')
    prev=X.empty()
    for cc,ll,ss,br,kk,i,n,fi,fn,tt in r:
        if fn>0:
            cc,ll,ss,kk=map(int,(cc,ll,ss,kk));prev[cc][ll].append((ss,cc*2+ll,kk,fi,fn))
    Ps,led=X.move(prev,xr,cap=100000);e,pe,_=X.corrected_bank('refined-last',xr,ar,Ps,led)
    banks=[a[(a[:,0]==c)&(a[:,1]==l)],r[(r[:,0]==c)&(r[:,1]==l)],t[(t[:,0]==c)&(t[:,1]==l)]]
    q=[b[c,l],d[c,l],e[c,l]];p=[pp[c,l],pd[c,l],pe[c,l]]
    for j,b,qv,pv in zip([j,k,f],banks,q,p):
        v=[x for x in j['banks'] if (x['c'],x['l'])==(c,l)][0]
        assert abs(v['W']-qv[5])<1e-17 and v['pressure']==pv
        assert abs(v['H']-(qv[4]-.5*np.dot(qv[1:4],qv[1:4])/qv[0]))<1e-8
    for v,row in zip([None,None,Ps[c][l]],banks):
        if v is not None:
            obs={tuple(z[2:5]):tuple(z[5:7])for z in row}
            assert all(obs[s,b,k]==(i,n)for s,b,k,i,n in v)
    return banks,q,p
def phase(q,p,I,N,dt,method='LSODA'):
    j=np.flatnonzero(N>0);a=fast.bank(X.K.M,X.K,q,p,I[j],N[j],dt,method)
    out={k:np.full_like(N,-1.) if k=='times' else np.zeros_like(N) for k in ('I','N','release','times')}
    for k in out:out[k][j]=a[k]
    return out
def main():
    banks,q,p=get();records=[];arrays={}
    bank_names=['coarse','early100','late100']
    for i,b in enumerate(banks):
        # same bank for each independent environmental change; keep water and H finite.
        for k in range(3):
            dt=220. if i<2 else 120.
            I,N=b[:,5],b[:,6];s=phase(q[k],p[k],I,N,dt)
            targetidx=np.flatnonzero((b[:,2]==seed)&(b[:,3]==(149 if i==2 else -1)))[0]
            root=s['times'][targetidx];assert 0<root<=dt
            records.append(dict(kind='cross',opening=bank_names[i],environment=bank_names[k],dt=dt,residentIndex=int(targetidx),root=float(root),seedCount=float(N[targetidx]),openingMantle=float(I[targetidx]),released=float(sum(s['release'])),initialS=float(X.K.M.pv(p[k],q[k][0]-q[k][5],q[k][5]-I.sum())/X.K.M.psat(X.K.M.temp(q[k][4]-.5*np.dot(q[k][1:4],q[k][1:4])/q[k][0],q[k][0]-q[k][5],q[k][5],I.sum())))))
            arrays[f'cross_{i}_{k}']=np.column_stack((I,N,s['I'],s['N'],s['times']))
    for i,b in enumerate(banks):
        I,N=b[:,5],b[:,6];dt=[200.,100.,100.][i];s=phase(q[i],p[i],I,N,dt)
        # 50s partition on same actual frozen bank is not a new moving trajectory.
        J,M=I.copy(),N.copy();times=np.full_like(N,-1.);release=np.zeros_like(N)
        for t in range(int(dt/50.)):
            u=phase(q[i],p[i],J,M,50.)
            times=np.where(u['times']>=0.,u['times']+50.*t,times);release+=u['release'];J,M=u['I'],u['N']
        err=float(max(abs(J-s['I'])/I));rt=float(max(abs(times-s['times'])));assert np.array_equal(M,s['N']) and np.array_equal(release,s['release']) and err<2e-7 and rt<2e-5
        archMass=float(max(abs(s['I']-b[:,7])/I));archRt=float(max(abs(s['times']-b[:,9])));assert np.array_equal(s['N'],b[:,8]) and archMass<2e-7 and archRt<3e-5
        arrays[f'semigroup_{i}']=np.column_stack((I,N,s['I'],s['N'],s['times'],J,M,times,b[:,7],b[:,8],b[:,9]))
        records.append(dict(kind='partition',opening=bank_names[i],environment=bank_names[i],dt=dt,subdt=50.,mantleError=err,rootError=rt,archiveMantleError=archMass,archiveRootError=archRt,exactRelease=True))
    # First 100s actual early environment, keep same population in its original bank;
    # next 100/120s use late prescribed W,H,p; suppress only intervening transport.
    b=banks[1];i0=b[:,5];n0=b[:,6];s=phase(q[1],p[1],i0,n0,100.)
    t=phase(q[2],p[2],s['I'],s['N'],120.);idx=np.flatnonzero(b[:,2]==seed)[0]
    assert t['times'][idx]>0.
    records.append(dict(kind='no-remap counterfactual',first100='early100',late='late100',residentRootAbsolute=float(t['times'][idx]+100.),residentRootLate=float(t['times'][idx]),residentCount=float(n0[idx]),mantleAfterEarly=float(s['I'][idx])))
    arrays['no_remap']=np.column_stack((i0,n0,s['I'],s['N'],s['times'],t['I'],t['N'],t['times']))
    # Independent DOP853 check on actual three controls with crossing (not archive adjustment).
    for i,b in enumerate(banks):
        I,N=b[:,5],b[:,6];dt=220. if i<2 else 120.;s=phase(q[i],p[i],I,N,dt,'DOP853');z=arrays[f'cross_{i}_{i}']
        err=float(max(abs(s['I']-z[:,2])/I));rt=float(max(abs(s['times']-z[:,4])));assert np.array_equal(s['N'],z[:,3]) and err<2e-7 and rt<2e-5
        records.append(dict(kind='independent',opening=bank_names[i],eventError=rt,mantleError=err,exactRelease=True))
        arrays[f'independent_{i}']=np.column_stack((s['I'],s['N'],s['times']))
    np.savez_compressed(P/'bank-control.npz',**arrays)
    (P/'bank-control.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n')
    print(json.dumps(records,indent=2))
if __name__=='__main__':main()
