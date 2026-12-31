"""Audit closed-source continuation, independent quadrature/stock differences.
The solver is used only for decoding the original phase/EOS/forcing and selected replay."""
import json, numpy as np
from scipy.integrate import quad
from experiment import old,opening,P,D,SOL
q=old.q;q182=old.q182;p=old.p;g=old.g
checks=0
def check(ok,why):
    global checks
    checks+=1
    if not ok: raise AssertionError(why)
def close(a,b,abs_tol=1e-8,rel_tol=0.):
    return np.allclose(a,b,atol=abs_tol,rtol=rel_tol)
def hs(t,mode):
    if t<=310. or mode=='constant': return t
    # Integrate directly from dry material polynomial, independent of primitive.
    def cp(u):
        a=u/1000.
        return 140.8749+47.15201*a-12.22770*a*a+1.721771*a*a*a-3.147210/(a*a)
    return 310.+quad(lambda u:cp(u)/cp(310.),310.,t,epsabs=1e-11)[0]
def hh(a,mode):
    return np.array([hs(v,mode) for v in np.asarray(a).ravel()]).reshape(a.shape)
def audit(label):
    r=json.loads((P/f'results-{label}.json').read_text())
    path=P/f'{label}.npz'
    with np.load(path) as archive: a={k:archive[k] for k in archive.files}
    x,Q,S,TD,y,T,src,meta=opening(label)
    state=[Q,S,TD,y,T]
    mode=r['mode'];C=x['Cdeep'];A=float(x['m'].area[0]);cap=src['cap']
    check(r['archiveSHA']==old.sha(path),('archive hash',label))
    check(r['parentSHA']==meta['parentSHA'] and r['epoch']==meta['epoch'],(label,'parent lineage'))
    for k,v in zip(('Q','S','TD','y','T'),state): check(np.array_equal(a[k],v),(label,k,'checkpoint'))
    check(np.array_equal(a['cap'],cap),(label,'unchanged cap'))
    rem0=float(np.dot(T-src['Tref'],cap))
    E0=q.total(Q,S,y,T,src,x)
    mass0=float(Q[:,:,5].sum()+S[:,0].sum()+y[1])
    check(abs(r['initialRemainingRelativeJ']-rem0*A)<.01,(label,'initial source'))
    clock=x['tstart'];toa=np.longdouble(0.);Fsum=np.longdouble(0.);dryface=0.;sourceface=0.;relbudget=0.;watererr=0.;press=[];porepress=[];Tsurf=[];TdMax=[];Tres=[];Tair=[];Wair=[];Wsurface=[];WporeL=[];Lsurface=[];reservoir=[]
    upcount=0;downcount=0
    for j,rec in enumerate(a['records']):
        Q1,S1,TD1,y1,T1,Fs,preS,preTD,preQ,sPre,phase,flux,ext=[a['steps_'+k][j] for k in ('Q','S','TD','y','T','F','preS','preTd','qPre','sPre','pore','flux','ext')]
        H=a['history'][j];dt=rec[0]
        check(dt>0 and abs(clock+dt/2-rec[1])<1e-8,(label,j,'continuous clock'))
        clock+=dt
        check(abs(clock-meta['epoch']-H[0])<1e-8 and H[1]==dt,(label,j,'clock archived'))
        # Whole source and receiving-face energy are opposite signs, no reset.
        if len(Fs):
            dE=cap*(T1-T);want=np.r_[Fs[1:]-Fs[:-1],-Fs[-1]]
            se=float(np.max(abs(dE-want)));sourceface=max(sourceface,se)
            check(se<3e-6,(label,j,'source cells'))
            dsoil=(hh(preTD,mode)-hh(TD,mode))@C
            check(abs(dsoil[0]-Fs[0])<3e-6,(label,j,'source receiver'))
            check(Fs[0]==H[3],(label,j,'source archived flux'))
            # Reconstruct the physical conductive law separately from the ledger.
            tf=preTD[0,-1]
            factor=(max(tf,310.)/310.)**3 if mode=='rad' else 1.
            K0=src['fraction']/(.5*src['bottomDz']/(src['lambdaSoil']*factor)+.5*src['depth']/src['n']/src['k'])
            expected=dt*np.r_[K0,np.full(src['n']-1,src['internal'])]*np.diff(np.r_[tf,T1])
            check(close(Fs,expected,3e-6),(label,j,'source conductive law'))
            Fsum+=np.longdouble(Fs[0]);upcount+=Fs[0]>0;downcount+=Fs[0]<0
            check(np.min(T1)>0,(label,j,'source physically positive'))
        else:
            check(H[3]==0.,(label,j,'no source flux'))
        rem=float(np.dot(T1-src['Tref'],cap))
        check(abs(rem-rem0+Fsum)<3e-6,(label,j,'inventory conservation'))
        check(np.max(abs(hh(preTD,mode)@C-preS[:,2]))<2e-6,(label,j,'pre enthalpy'))
        check(np.max(abs(hh(TD1,mode)@C-S1[:,2]))<2e-6,(label,j,'post enthalpy'))
        d=(hh(TD1,mode)-hh(preTD,mode))*C;f=flux-np.c_[flux[:,1:],np.zeros(1)]
        err=np.max(abs(d-f));dryface=max(dryface,float(err))
        check(err<2e-5,(label,j,'dry faces',err))
        # Dry internal face rate uses one shared harmonic conductivity.
        fac=np.maximum(TD1,310.)**3/310.**3 if mode=='rad' else np.ones_like(TD1)
        kh=x['K'][:,1:]*2/(1/fac[:,:-1]+1/fac[:,1:])
        expect=dt*kh*(TD1[:,:-1]-TD1[:,1:])
        check(close(flux[:,1:],expect,3e-6),(label,j,'dry conductive law'))
        Ts,bulk,L=g.surface_decode(S1,p,q182.CS,q182.CD)
        geo=q182.atm.geometry(Q1,x['z'],p)[1]
        check(g.Tlo<=Ts[0]<=g.Thi and g.Tlo<=bulk[0]<=g.Thi,(label,j,'Q45 bounds'))
        check(np.min(TD1)>=g.Tlo and max(np.max(TD1),np.max(preTD))<=old.HI,(label,j,'dry receiver range'))
        check(np.all(np.isfinite(geo['T'])) and np.allclose(phase,q182.phase(y1,x['V']),rtol=0,atol=1e-10),(label,j,'pore and air'))
        check(close(Ts[0],H[6],1e-9) and close(L[0],H[7],1e-11),(label,j,'surface phase'))
        check(geo['Pb'][0]>0 and phase[-1]>=0 and phase[-2]>0,(label,j,'positive pressure'))
        check(np.array_equal(y[:2],y1[:2]),(label,j,'sealed pore masses'))
        mass=float(Q1[:,:,5].sum()+S1[:,0].sum()+y1[1])
        we=abs(mass-mass0);watererr=max(watererr,we)
        check(we<1e-10,(label,j,'whole water'))
        toa+=np.longdouble(H[2]);dr=q.total(Q1,S1,y1,T1,src,x)-E0;dr[2]-=toa
        err=float(np.max(abs(dr)/np.maximum(1.,abs(E0))));relbudget=max(relbudget,err)
        check(err<2e-10,(label,j,'coupled cumulative'))
        check(close(np.asarray(dr,float),H[-4:],3e-6),(label,j,'archived residual'))
        Tsurf.append(float(Ts[0]));TdMax.append(float(np.max(TD1)));Tres.append(float(phase[0]));Tair.append(geo['T'][0].tolist());press.append(float(geo['Pb'][0]));porepress.append(float(phase[-2]+phase[-1]));Wair.append(float(Q1[:,:,5].sum()));Wsurface.append(float(S1[0,0]));WporeL.append(float(phase[3]));Lsurface.append(float(L[0]));reservoir.append(rem*A)
        Q,S,TD,y,T=Q1,S1,TD1,y1,T1
    n=r['nSteps'];check(n==len(a['history']) and n>0,(label,'nsteps'))
    check(abs(clock-meta['epoch']-r['acceptedSeconds'])<1e-8,(label,'accepted elapsed'))
    check(abs(float(Fsum)-r['sourceNetJm2'])<3e-6,(label,'finite total delivered'))
    check(abs(rem*A-r['finalRemainingRelativeJ'])<.01,(label,'finite source remaining'))
    if r['failure']:
        previous=[v.copy() for v in (Q,S,TD,y,T)]
        try: old.step(Q,S,TD,y,T,src,x,r['failure']['trialRecord'],mode,r['micro'])
        except (ValueError,RuntimeError,ArithmeticError) as e: check(str(e)==r['failure']['error'],(label,'reproduced failure'))
        else: raise AssertionError((label,'failure not reproduced'))
        check(all(np.array_equal(a,b) for a,b in zip(previous,(Q,S,TD,y,T))),(label,'atomic failure'))
    # Independently regenerate solar/orbital records at exact recorded step boundaries.
    # No interpolation across forcing; only nominal steps except any explicitly recorded splits.
    expected=old.q164.forcing(r['requestedSeconds'],r['dt'],x['day'],x['tstart'])
    if not r['splits']:
        check(np.array_equal(np.array(expected[:n]),a['records']),(label,'orbital record exact'))
    # Selected deterministic replay from archived actual states, not full duplicate
    # all-step run; checks opening, peak-surface, end.
    exactReplay=0
    for j in sorted({0,int(np.argmax(Tsurf)),n-1}):
        rr=a['records'][j]
        st=[a[k] if j==0 else a['steps_'+k][j-1] for k in ('Q','S','TD','y','T')]
        got=old.step(*st,src,x,rr,mode,min(r['micro'],rr[0]))
        for k,b in zip(('Q','S','TD','y','T'),got[:5]):
            check(np.array_equal(b,a['steps_'+k][j]),(label,j,k,'exact native step replay'))
            exactReplay+=1
    absolute_time=a['history'][:,0]+meta['epoch']
    def peak(v):
        j=int(np.argmax(v));return dict(value=float(v[j]),epoch=float(absolute_time[j]),elapsedSols=float(a['history'][j,0]/SOL))
    bins=[]
    for sol in range(1,int(np.ceil(r['acceptedSeconds']/SOL))+1):
        ids=np.where((a['history'][:,0]>(sol-1)*SOL)&(a['history'][:,0]<=sol*SOL))[0]
        if len(ids)==0: continue
        j=ids[-1];bins.append(dict(sol=sol,lastAcceptedSols=float(a['history'][j,0]/SOL),lastAcceptedEpoch=float(absolute_time[j]),sourceRemainingJ=reservoir[j],netSourceJm2=float(np.sum(a['history'][ids,3])),surfaceMinK=float(np.min(np.array(Tsurf)[ids])),surfaceMaxK=float(np.max(np.array(Tsurf)[ids])),surfaceLastK=Tsurf[j],deepMaxK=float(np.max(np.array(TdMax)[ids])),pressurePa=press[j],porePressurePa=porepress[j],poreTemperatureK=Tres[j],atmosphericWaterKgM2=Wair[j]))
    return dict(label=label,nSteps=n,dryFaceResidualJm2=dryface,sourceFaceResidualJm2=sourceface,maxRelativeBudget=relbudget,waterInvariantKgM2=watererr,exactReplayArrays=exactReplay,initialSourceStockJ=rem0*A,finalSourceStockJ=rem*A,finiteDeliveredFraction=(rem0-rem)/rem0 if rem0 else 0.,grossOutJm2=r['sourceGrossOutJm2'],grossInJm2=r['sourceGrossInJm2'],outwardSteps=int(upcount),inwardSteps=int(downcount),surfacePeak=peak(Tsurf),deepPeak=peak(TdMax),porePeak=peak(Tres),maxSurfaceLiquidKgM2=float(max(Lsurface)),maxPoreLiquidKgM2=float(max(WporeL)),finalSurfaceK=Tsurf[-1],finalPoreK=Tres[-1],finalAirK=Tair[-1],pressureRangePa=[min(press),max(press)],porePressureRangePa=[min(porepress),max(porepress)],finalPressurePa=press[-1],finalPorePressurePa=porepress[-1],finalWaterAtmosphereKgM2=Wair[-1],finalWaterSurfaceKgM2=Wsurface[-1],daily=bins)
def controls():
    x,Q,S,TD,y,T,src,meta=opening('mineral')
    rec=old.q164.forcing(3600.,3600.,x['day'],x['tstart'])[0]
    # Explicitly invalid dry receiver and individually valid receiver whose
    # finite source trial would cross the 350 K bound. Both must fail atomically.
    for temp in (350.01,349.999):
        d=TD.copy();s=S.copy();d[0,-1]=temp;s[:,2]=old.h(d,'mineral')@x['Cdeep']
        inputs=[Q.copy(),s,d,y.copy(),T.copy()];before=[v.copy() for v in inputs]
        try:
            old.step(*inputs,src,x,rec,'mineral',60.)
        except (ValueError,RuntimeError,ArithmeticError) as e:
            check('dry analogue outside' in str(e),('heat domain guard',temp,str(e)))
        else:
            raise AssertionError(('heat domain guard missing',temp))
        check(all(np.array_equal(a,b) for a,b in zip(inputs,before)),('atomic dry domain guard',temp))
if __name__=='__main__':
    controls()
    rows=[audit(l) for l in ('mineral','rad','none','refined')]
    # Compare matched actual accepted time samples (common exact forcing midpoints not necessary
    # for different dt; the output time itself matters). No prediction for between samples.
    by={r['label']:r for r in rows}
    pairs=[]
    for key in ('rad','none','refined'):
        with np.load(P/'mineral.npz') as ff: a={k:ff[k] for k in ff.files}
        with np.load(P/f'{key}.npz') as ff: b={k:ff[k] for k in ff.files}
        times,j,k=np.intersect1d(a['history'][:,0],b['history'][:,0],return_indices=True)
        check(len(times)>0,(key,'common windows'))
        h,f=a['history'][j],b['history'][k]
        pairs.append(dict(case=key,commonSamples=len(times),lastTimeSols=float(times[-1]/SOL),lastSurfaceDeltaK=float(f[-1,6]-h[-1,6]),maxAbsSurfaceDeltaK=float(np.max(abs(f[:,6]-h[:,6]))),lastDeepMaxDeltaK=float(np.max(f[-1,15:20])-np.max(h[-1,15:20])),lastPoreDeltaK=float(f[-1,8]-h[-1,8]),lastAirWaterDeltaKgM2=float(f[-1,20]-h[-1,20])))
    result=dict(checks=checks,cases=rows,matchedComparisons=pairs,experimentSHA=old.sha(P/'experiment.py'),verifySHA=old.sha(P/'verify.py'))
    (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v if k!='cases' else [{i:j for i,j in x.items() if i!='daily'} for x in v] for k,v in result.items()},indent=2),flush=True)
