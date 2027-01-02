"""Independent exact chronological allocation witnesses
and scalar polynomial/caloric/saturation reconstruction of archived ground stages.
No experiment import, live/weather solver, optical lookup, or source changes.
"""
from pathlib import Path
import numpy as np, json, hashlib, math
from fractions import Fraction
P=Path(__file__).resolve().parent;D=P.parent
R=json.load(open(D/'Q-59/results.json'))['dryR']; RV=461.5; CP=735.; CPV=1871.5; TM=273.16; G=3.71; CS=4e4
LAT=lambda t: RV*(5723.265+3.53068*t-.00728332*t*t)
V0=270000.+LAT(180.)-CPV*180.
hv=lambda t:V0+CPV*t
hi=lambda t:hv(t)-LAT(t)
logIce=lambda t:9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t
logLiquid=lambda t:54.842763-6763.22/t-4.210*math.log(t)+.000367*t+math.tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t)
off=logIce(TM)-logLiquid(TM)
es=lambda t:math.exp(logIce(t) if t<=TM else logLiquid(t)+off)
# independent smooth stable quadratic root for ice specific enthalpy: a t²+b t+c
ha=RV*.00728332; hb=CPV-RV*3.53068; hc=V0-RV*5723.265
qroot=lambda a,b,c: -2*c/(b+math.sqrt(b*b-4*a*c))
def air(q):
    mass=float(q[0]);w=float(q[5]);v=float(q[6]);i=max(0.,w-v);d=mass-w
    ke=.5*sum((float(y)/mass)**2 for y in q[1:4]);h=q[4]-ke*mass
    return qroot(i*ha,CP*d+CPV*v+hb*i,v*V0+i*hc-h),ke
def surf(w,E):
    if w==0:return E/CS
    t=qroot(w*ha,CS+w*hb,w*hc-E);assert 155<=t<TM
    return t
def grant(q,over,w,E,dt):
    t=surf(w,E);assert w==0 or t<TM
    # In all archived wet exchange stages T < triple. For unoccupied warm
    # dry ground no atmospheric vapour/settled mass: thermal branch irrelevant.
    if t>TM:assert w==0
    p=G*over; pv=p*RV*q[6]/(R*(q[0]-q[5])+RV*q[6]);want=dt*3e-7*(pv-es(t))
    x=min(want,q[6]) if want>=0 else max(want,-w)
    T,ke=air(q)
    adv=x*hv(T if x>=0 else t)+max(0.,x)*ke
    return x,adv,t
def F(x):return Fraction.from_float(float(x))
def witness(W,arr,ex,ends,sel,prefer):
    """Lot allocator, independent of aggregate recurrence. Exact arithmetic.
    On a depleted represented bank destroy every surviving label; explicit tiny
    representation mismatch is charged to separate unlabelled escrow.
    """
    lots=[(False,F(W))]; result=[]; losses=[]; adds=[]; born=[]
    for j in range(len(ends)):
        s=sum((F(x) for x,t in zip(arr[j],sel[j]) if t),Fraction())
        o=sum((F(x) for x,t in zip(arr[j],sel[j]) if not t),Fraction())
        lots.extend(((True,s),(False,o)))
        raw=sum((v for t,v in lots),Fraction())
        dep=F(max(ex[j],0.))
        assert not dep # actual archives no positive vapor deposit
        final=F(ends[j])
        evap=max(Fraction(),raw-final)
        extra=max(Fraction(),final-raw)
        # Exact binary stock reconciliation; not physical new water.
        assert abs(float(evap)-max(-ex[j],0.))<2e-14
        assert float(extra)<2e-14
        losses.append(float(evap));adds.append(float(extra));born.append((float(s),float(o+extra)))
        order=sorted(range(len(lots)),key=lambda i:lots[i][0]!=prefer)
        left=evap
        for i in order:
            t,v=lots[i];take=min(v,left);lots[i]=(t,v-take);left-=take
        assert left==0
        lots.append((False,extra)); assert sum((v for t,v in lots),Fraction())==final
        assert all(v>=0 for t,v in lots)
        result.append(float(sum((v for t,v in lots if t),Fraction())))
    return np.array(result),np.array(losses),np.array(born)
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
SOURCE={'coarse':['Q-192/coarse-first.npz'],'refined':['Q-192/refined-first.npz','Q-192/refined-last.npz'],'carrier50':[f'Q-220/carrier-{x}.npz' for x in range(1,5)]}
def main():
    report=json.load(open(P/'results.json')); checks=0;worst={k:0. for k in ('phaseK','actualX','actualE','offX','offE','label','stockJ','stockKg')}
    exactAll=0
    for n,h in report['sources'].items():assert sha(D/n)==h;checks+=1
    A=np.load(D/'Q-53/mesh-320.npz')['meshArea']
    for mode,names in SOURCE.items():
        a=dict(np.load(P/f'{mode}.npz'));assert sha(P/f'{mode}.npz')==report['cases'][mode]['sha'];assert np.array_equal(a['area'],A);checks+=A.size
        for j,name in enumerate(names):
            f=dict(np.load(D/name))
            for k,orig in [('W0',f['s0'][:,0]),('W1',f['s'][:,0]),('arrivalBins',f['groundCohortI']),('x',f['deposited']-f['evaporated'])]:
                assert np.array_equal(a[k][j],orig);checks+=orig.size
            for c in range(320):
                # independently forward-telescope actual local stage q, rather than reversing localQ
                pre=sum((f[k][c].astype(np.longdouble) for k in ('q0','mix_dq','fall_dq','rad_dq')),np.zeros((2,8),np.longdouble)).astype(float)
                q=pre[0].copy();t,ke=air(q);m=math.fsum(f['groundCohortI'][c])
                e=m*(hi(t)+ke) if m else 0.
                packet=np.zeros(8);packet[0]=packet[5]=m;packet[1:4]=m*q[1:4]/q[0];packet[4]=e
                E=f['s'][c,1]+math.fsum(f['ground_dq'][c,:,4]);w=f['s0'][c,0];wf=w+m;ef=E+e
                qf=q-packet
                x,adv,ts=grant(qf,pre[:,0].sum()-m,wf,ef,float(f['record'][0]))
                xo,ao,tso=grant(q,pre[:,0].sum(),w,E,float(f['record'][0]))
                expected={'phaseK':abs(ts-a['preVapT'][j,c]),'actualX':abs(x-a['x'][j,c]),'actualE':abs(ef+adv-f['s'][c,1]),'offX':abs(xo-a['offX'][j,c]),'offE':abs(E+ao-a['offE'][j,c]),'stockJ':abs((ef+adv-E)+math.fsum(f['ground_dq'][c,:,4])),'stockKg':abs(wf+x-f['s'][c,0])}
                cap={'phaseK':1e-9,'actualX':1e-10,'actualE':1e-5,'offX':1e-10,'offE':1e-5,'stockJ':1e-5,'stockKg':1e-10}
                for k,v in expected.items():assert v<cap[k],(mode,j,c,k,v);worst[k]=max(worst[k],v);checks+=1
                endT=surf(float(f['s'][c,0]),float(f['s'][c,1]));assert abs(endT-a['endT'][j,c])<1e-8 and a['endL'][j,c]==0;checks+=2
                offT=surf(w+xo,E+ao);assert abs(offT-a['offT'][j,c])<1e-8 and a['offL'][j,c]==0 and not a['offGuard'][j,c];checks+=3
                if f['s'][c,0]>0:assert endT<TM and a['meltGap'][j,c]>0;checks+=2
        for i,k in enumerate(a['labels']):
            for c in range(320):
                W=a['W0'][0,c];arr=a['arrivalBins'][:,c];ex=a['x'][:,c];ends=a['W1'][:,c];sel=a['arrivalGroups'][i,:,c].astype(bool)
                low,ev,born=witness(W,arr,ex,ends,sel,True);high,ev2,born2=witness(W,arr,ex,ends,sel,False)
                exactAll+=2
                assert np.array_equal(ev,ev2) and np.array_equal(born,born2);checks+=2*len(ends)
                target=a['bounds'][i,:,:,c]
                for comp,stored in [(low,target[:,0]),(high,target[:,1])]:
                    err=float(np.max(abs(comp-stored)));worst['label']=max(worst['label'],err);assert err<2e-14;checks+=len(ends)
                assert np.all(target[ends==0]==0);checks+=np.count_nonzero(ends==0)*3
                assert np.all(low<=high+2e-14);checks+=len(ends)
                assert np.all(target[:,2]>=low-2e-14)&np.all(target[:,2]<=high+2e-14);checks+=2*len(ends)
    out=dict(status='PASS',checks=int(checks),exactAllocationWitnesses=exactAll,maximumResidual=worst,
             scope='Independent scalar reconstruction, exact finite per-lot extreme witnesses incl recorded zero banks, Separate numerical LP oracle verified by independent reviewer, see separate receipt. No independent rerun of atmospheric/cloud optics.')
    (P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
