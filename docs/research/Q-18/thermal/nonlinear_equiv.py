#!/usr/bin/env python3
"""Check exact scaling equivalence with nonlinear radiation, finite CO2 frost, and exact Q15 opening cases.
Physical geometric coordinates change; preserve each original cell mass heat capacity + resistance.
No attempt to infer actual depth from one initial state."""
from pathlib import Path
import math, json, os, sys, hashlib
HERE=Path(__file__).resolve().parent
candidates=[Path(os.environ['Q18_Q17_ROOT']) if 'Q18_Q17_ROOT' in os.environ else None,HERE.parent.parent/'Q-17'/ 'thermal',HERE.parent/'mars-live-q17/docs/research/Q-17/thermal']
q17=next((x for x in candidates if x and (x/'cases.json').exists()),None)
if not q17:raise RuntimeError('Set Q18_Q17_ROOT to Q17 thermal folder')
sys.path.insert(0,str(q17))
import thermal as q
def col(I,Cscale,n,opening,m):
    """Build physically changed widths, Cv and conductivities then independent FV oracle using Q17 forward elimination.
    Equivalent node locations in heat-capacity coordinates, bottom geometric distance may change."""
    widths=[];k=[];C=[];owners=[]
    ns=(32,8,4,2,1,1,1,1,1,1)
    for j,d in enumerate(q.TH):
      for t in range(ns[j]):
        width=d/ns[j]/(Cscale if j<2 else 1);Cv=(1e6*Cscale if j<2 else 1.55e6);inertia=I if j<2 else 800
        widths.append(width);k.append(inertia**2/Cv);C.append(width*Cv);owners.append(j)
    o=q.O(I,1,n,opening,m)
    assert len(o.t)==len(k)
    K=[1/(d/2/k1+dd/2/k2)for d,k1,dd,k2 in zip(widths,k,widths[1:],k[1:])]
    # Build identical coordinate-discretization constructor without hiding transformation of real coefficients.
    o.C=C;o.K=K;o.ds=widths;o.kl=K[0];o.l=[];o.u=[];o.di=[]
    for j in range(1,len(C)):
        left=K[j-1];right=K[j] if j<len(K) else 0
        o.l.append(-left if j>1 else 0);o.u.append(-right);o.di.append(C[j]/o.dt+left+right)
    for i in range(1,len(o.l)):o.l[i]/=o.di[i-1];o.di[i]-=o.l[i]*o.u[i-1]
    z=[0.]*len(o.di);z[0]=o.kl;o.v=o.solve(z);return o
def run():
    raw=(q17/'cases.json').read_bytes();out={'fixtureSha256':hashlib.sha256(raw).hexdigest(),'convention':'identical capacity coordinate initial states, not fixed geometric bottom/known depth','cases':[]}
    for x in json.loads(raw)['cases']:
      variants=[col(250,s,96,x['openingSoil'],x['m0'])for s in (.55,1.,1.55)];a=q.latitude_ab(*x['latBounds'],x['Ls']);sc=q.mean_insol(a,-math.pi,math.pi)
      ep0=(.96+.87*x['m0'])/(1+x['m0']);dw=x['netLWsurface']/ep0+q.SIG*x['closingSoil'][0]**4
      energies=[sum(c*(t-150)for c,t in zip(o.C,o.t))for o in variants];Tdelta=Mdelta=Emax=0;depo=sub=0;grossClimate=[]
      for j in range(96):
        sw=x['solarAbsorbed']*q.mean_insol(a,-math.pi+2*math.pi*j/96,-math.pi+2*math.pi*(j+1)/96)/sc
        one=[]
        for o in variants:
          # Use identical prescribed flux; nonlinear emitted IR, explicit frost heat capacity and finite mass.
          ts,dm,r=o.advance(sw,dw,x['H'],x['lowerK'],q.frost(x['pcClosing']),ep0,gas=10000-o.m)
          one.append((ts,dm,o.m,r))
        Tdelta=max(Tdelta,max(z[0]for z in one)-min(z[0]for z in one))
        Mdelta=max(Mdelta,max(z[2]for z in one)-min(z[2]for z in one))
        Emax=max(Emax,max(abs(z[3])for z in one));depo+=max(0,one[1][1]);sub+=max(0,-one[1][1])
      out['cases'].append(dict(lat=x['lat'],Ls=x['Ls'],openEnergyMaxDifferenceJm2=max(energies)-min(energies),maxDeltaSkinK=Tdelta,maxDeltaMassKgM2=Mdelta,maxStepClosureJm2=Emax,controlGrossDepositKgM2=depo,controlGrossSublimateKgM2=sub,scaledLayerDepthM=[.12/.55,.12,.12/1.55],wholeColumnDepthsM=[sum(o.ds)for o in variants]))
    (HERE/'nonlinear.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');return out
if __name__=='__main__':run()
