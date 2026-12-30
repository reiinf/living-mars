"""Conditional bulk pressure-proxy donor transport on the actual Q75 phase/radiation path.
Not momentum equations: finite normalized total-column gradient drives mass,
transported packet has actual donor mixture and sensible enthalpy. Optional
independent symmetric exchange of both species representing tracer mixing.
"""
from pathlib import Path
import sys,importlib.util,json,hashlib,time
import numpy as np
P=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q75_bulk_model',P/'model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);q70=m.q70
Base=m.Exchange
class BulkExchange:
 TRA=1e6
 instance=None
 def __init__(self,grid,kappa):
  self.W=np.array([v['w'] for v in grid]);self.pf=np.array([v['pFactor'] for v in grid]);self.a=self.W*self.pf;self.kappa=float(kappa);n=len(grid);self.cache={};self.tracer=Base(grid,self.TRA)
  ctr=np.array([.5*(v['u']+v['v']) for v in grid]);x=np.array([v['v'] for v in grid[:-1]]);self.K=kappa/m.R**2*(1-x*x)/(2*np.diff(ctr));self.rate=self.K*(1/self.a[:-1]+1/self.a[1:]);self.maxGross=0.;self.maxColumnSum=0.;self.minCoeff=1.;self.maxTransportResidual=0.;self.bulkMoveC=0.;self.bulkMoveI=0.;self.substeps=0;self.negativeDonors=0;BulkExchange.instance=self
 def transfer(self,c,i,E,dt):
  if dt<0 or not np.isfinite(dt):raise ValueError('bulk dt')
  X=self.W[:,None]*np.column_stack((c,i,E));before=X.copy();n=len(self.W);P=self.tracer.matrix(dt/2).copy();X=P@X
  # Pair solutions integrated with a symmetric even/odd sweep, each exact
  # for the piecewise-linear total-column gradient of that edge. Limit
  # splitting via fixed maximum pair rate*subdt (not a fitted gas constraint).
  steps=max(1,int(np.ceil(dt*np.max(self.rate)/.5)));h=dt/steps;self.substeps+=steps
  def pair(j,t,X,P):
   if len(j)==0:return
   o=j+1;M=X[:,0]+X[:,1];a,b=self.a[j],self.a[o];transfer=(M[j]/a-M[o]/b)*(a*b/(a+b))*(-np.expm1(-self.rate[j]*t));donor=np.where(transfer>=0,j,o);recv=np.where(transfer>=0,o,j);frac=np.divide(abs(transfer),M[donor],out=np.zeros_like(transfer),where=M[donor]>0)
   if np.any(frac<0)|np.any(frac>1):raise ArithmeticError('bulk finite donor')
   self.maxGross=max(self.maxGross,float(frac.max()));packet=frac[:,None]*X[donor];self.bulkMoveC+=float(np.sum(packet[:,0]));self.bulkMoveI+=float(np.sum(packet[:,1]));coef=frac[:,None]*P[donor];X[donor]-=packet;X[recv]+=packet;P[donor]-=coef;P[recv]+=coef
   if np.any(X[:,:2]<0):raise ArithmeticError('bulk negative inventory')
  even=np.arange(0,n-1,2);odd=np.arange(1,n-1,2)
  for _ in range(steps):pair(even,h/2,X,P);pair(odd,h,X,P);pair(even,h/2,X,P)
  T=self.tracer.matrix(dt/2);X=T@X;P=T@P
  # Actual state-dependent packet transfer matrix is nonnegative, stochastic.
  self.maxColumnSum=max(self.maxColumnSum,float(np.max(abs(P.sum(axis=0)-1))));self.minCoeff=min(self.minCoeff,float(P.min()));self.cache[dt]=P
  if self.maxColumnSum>1e-12 or self.minCoeff<0:raise ArithmeticError('bulk packet operator nonconservative')
  scale=np.maximum(1,np.sum(abs(before),axis=0));err=float(max(np.max(abs(np.sum(X,axis=0)-np.sum(before,axis=0))/scale),np.max(abs(X-P@before)/np.maximum(1,np.max(abs(X),axis=0)))))
  self.maxTransportResidual=max(self.maxTransportResidual,err)
  return *(X/self.W[:,None]).T,err

def verify_bulk():
 rng=np.random.default_rng(7555);F=q70.forcing(18,687);grid=F['grid'];W=np.asarray([v['w'] for v in grid]);records=[];old=BulkExchange.TRA
 for kappa in (1e6,1e7,1e8):
  for tr in (0.,1e6):
   BulkExchange.TRA=tr;X=BulkExchange(grid,kappa)
   for _ in range(16):
    c=rng.uniform(0,200,len(W));i=rng.uniform(0,20,len(W));c[rng.random(len(W))<.2]=0;i[rng.random(len(W))<.2]=0;Ta=rng.uniform(95,300,len(W));E=(c+i)*q70.hg(Ta);cn,in_,ee,err=X.transfer(c,i,E,43200.)
    # Sum independently over area; donor mixture enthalpy accompanies packet.
    oldv=np.column_stack((c,i,E));newv=np.column_stack((cn,in_,ee));r=float(np.max(abs(W@(newv-oldv))/np.maximum(1,W@abs(oldv))));assert r<1e-12 and np.min(cn)>=0 and np.min(in_)>=0
   records.append(dict(kappa=kappa,tracer=tr,maxGross=X.maxGross,maxResidual=X.maxTransportResidual,columnSum=X.maxColumnSum,minCoefficient=X.minCoeff))
 # Exact 2-cell donor flow: c/i/E all move from same donor fraction to receiver.
 BulkExchange.TRA=0.;grid2=[dict(w=.5,pFactor=1.,u=-1.,v=0.),dict(w=.5,pFactor=1.,u=0.,v=1.)];X=BulkExchange(grid2,1e7);c=np.array([120.,30.]);i=np.array([10.,20.]);E=(c+i)*q70.hg(np.array([200.,180.]));dt=86400.;cc,ii,ee,err=X.transfer(c,i,E,dt);a=.5;d=.5*a*((130/a*a)-(50/a*a))*(-np.expm1(-2e7/m.R**2*dt));frac=d/(.5*130);expected=np.column_stack((c,i,E));packet=expected[0]*frac;expected[0]-=packet;expected[1]+=packet;calc=np.column_stack((cc,ii,ee));exact=float(np.max(abs(calc-expected)/np.maximum(1,abs(expected))));assert exact<1e-12
 BulkExchange.TRA=old;return dict(randomCases=96,records=records,twoCellAnalyticRelative=exact)

def main():
 verify=verify_bulk();rows=[];force=q70.forcing(36,1374);source=hashlib.sha256((P/'model.py').read_bytes()).hexdigest()
 # Two no-fit controls: κbulk=1e7, κtracer=0 and κtracer=1e6. Same Q75
 # radiation/local phase and finite inventory; not claiming these are measured.
 orig=m.Exchange
 for tracer in (0.,1e6):
  BulkExchange.TRA=tracer;m.Exchange=BulkExchange;t=time.process_time()
  try:
   r,data=m.run(kappa=1e7,forcing_input=force);r.update(status='pass',bulkKappa=1e7,tracerKappa=tracer,CPU=time.process_time()-t,coupling='conditional local bulk donor flow down normalized total-column gradient plus symmetric tracer exchange')
   X=BulkExchange.instance;r.update(bulkMaxGross=X.maxGross,bulkMaxColumnError=X.maxColumnSum,bulkMinCoefficient=X.minCoeff,bulkMaxTransportResidual=X.maxTransportResidual,bulkAttemptedTransferredCO2KgM2=X.bulkMoveC,bulkAttemptedTransferredInertKgM2=X.bulkMoveI,bulkSubsteps=X.substeps);rows.append(r);print(tracer,r['capPeaks'],r['observedDomain'],r['massClosureKgM2'],r['inertClosureKgM2'],flush=True)
   # Archive compact diagnostics only; exact full model replay available and no huge series.
  except (RuntimeError,ValueError,FloatingPointError) as e:
   r=dict(bulkKappa=1e7,tracerKappa=tracer,status='fail closed',reason=str(e),CPU=time.process_time()-t);rows.append(r);print(tracer,r,flush=True)
  finally:m.Exchange=orig
 assert hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==source
 (P/'bulk-results.json').write_text(json.dumps(dict(modelSha=source,bulkSha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),verify=verify,runs=rows),indent=2,allow_nan=False))
if __name__=='__main__':main()
