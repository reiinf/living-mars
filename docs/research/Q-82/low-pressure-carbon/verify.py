import json,math,random,hashlib,statistics
from pathlib import Path
from scipy.optimize import brentq
import run,model as m
q=m.q;b=m.b;P=m.P
D=json.loads(Path('results.json').read_text());checks=0;worst={}
def test(ok):
 global checks
 assert ok;checks+=1
def near(k,a,c,tol):
 v=abs(a-c);worst[k]=max(worst.get(k,0.),v);test(v<=tol)
for f,h in D['inputs'].items():test(hashlib.sha256((P/f).read_bytes()).hexdigest()==h)
test(len(m.ROWS)==28)
for x,g in m.NODES.items():
 for Tn in (278,308):
  T,H=g[Tn];near('source geometric mean',math.exp(m.profile(T,x)),H,1e-12)
# Independent explicit two-point reciprocal-temperature log-H and salting slope.
rng=random.Random(826);enthalpy={}
for x in m.NODES:
 a,ha=m.NODES[x][278];c,hc=m.NODES[x][308];enthalpy[str(x)]=m.R*(math.log(hc)-math.log(ha))/(1/c-1/a)
for _ in range(120):
 T=rng.uniform(279,307);mm=rng.uniform(0,3);xx=mm*m.MW/(1+mm*m.MW)
 xs=list(m.NODES);i=next(i for i,v in enumerate(xs) if v>=xx);x0,x1=xs[i-1:i+1];m0=x0/(1-x0)/m.MW;m1=x1/(1-x1)/m.MW
 def calc(x):
  a,ha=m.NODES[x][278];c,hc=m.NODES[x][308];return ha*(hc/ha)**((1/T-1/a)/(1/c-1/a))
 h=calc(x0)*(calc(x1)/calc(x0))**((mm-m0)/(m1-m0));near('direct K',m.zheng(T,mm),1/(m.MW*h*1e6),1e-19)
 # actual Q76 finite original law exact; both equilibrium choices preserve gas-adjusted stock
 site=rng.choice(['valles','hellas']);f=rng.uniform(.02,.95);ns,G=run.raw(site,f);j=rng.randrange(2);a=ns[j];g=G[j]
 for name in ('HD','Zheng'):
  x,h=m.equilibrium(a,g,m.law(name));z=x.state();near('finite carbon',x.D+h,a.D+g,1e-16);near('background',x.I-h,a.I-g,1e-16);near('E',x.E,a.E,1e-10);near('molecular equilibrium',x.D,m.law(name)(z['t']+b.T0,z['m'])*h*m.R*(z['t']+b.T0)/z['Vg']*z['w'],1e-12)
  if name=='HD':
   ref,rg,_=q.equilibrium(a,g);near('actual Q76 replay',x.D,ref.D,1e-15);near('actual Q76 replay',h,rg,1e-15)
for k,c in D['cases'].items():
 totals=[]
 for key in ('initial_raw','initial','final'):
  rows=c[key];ns=[q.Box(**x['box']) for x in rows];G=[x['gas_C'] for x in rows];totals.append(q.totals(ns,G))
  for x,a,g in zip(rows,ns,G):
   z=q.check_label(a,g);near('archived pressure',x['pC'],g*q.R*(z['t']+b.T0)/z['Vg'],1e-8);near('archive inverse energy',z['E'],a.E,1e-8)
   if key!='initial_raw':near('archive equilibrium',a.D,m.law(c['law'])(z['t']+b.T0,z['m'])*x['pC']*z['w'],1e-12)
 for t in totals[1:]:
  for p,v in totals[0].items():near('archive stock '+p,t[p],v,1e-8 if p=='E' else 1e-12)
 for p,v in c['max_error'].items():near('all steps '+p,v,0.,1e-8 if p=='E' else 1e-12)
 # independently reconcile integrated liquid-only ledger when gas cut
 if not c['gas'] and not c['liquid']:test(all(v==0 for v in c['flux'].values()));test(c['initial']==c['final'])
for site,roots in D['initial_head_reversal_fraction'].items():
 for name,root in roots.items():near('threshold initial head',run.head(site,root,m.law(name)),0.,1e-6)
 for suffix in ('near','near_fine'):
  a=D['cases'][f'{site}_HD_{suffix}'];c=D['cases'][f'{site}_Zheng_{suffix}'];test(a['initial_raw']==c['initial_raw']);test(a['flux']['water_kg']*c['flux']['water_kg']<0)
# matched Q76 nominal and mirrored alternative
for site,ref in [('valles','coupled'),('hellas','Hellas')]:
 c=D['cases'][site+'_HD_nominal'];a=run.base[ref];near('Q76 nominal replay',c['flux']['water_kg'],a['liquid_flux']['water_kg'],1e-15)
a=D['cases']['valles_Zheng_nominal'];c=D['cases']['Valles_Zheng_mirror'];test(a['final']==list(reversed(c['final'])))
for k,v in a['flux'].items():near('mirror '+k,v,-c['flux'][k],1e-10)
for T,mm in [(278,0.),(309,0.),(290,-.1),(290,3.01)]:
 try:m.zheng(T,mm);raise AssertionError('outside source support accepted')
 except ValueError:checks+=1
for fn in (lambda: m.equilibrium(q.replace(run.raw('valles',.89)[0][0],I=1.),.89,m.law('Zheng')),lambda: m.step(*run.raw('valles',.89),b.PathEdge(1,0),q.q.Liquid(0,1),15,m.law('HD'))):
 try:fn();raise AssertionError('unsupported pressure or edge accepted')
 except ValueError:checks+=1
Path('verification.json').write_text(json.dumps(dict(checks=checks,worst=worst,apparent_dH_Jmol_by_source_x=enthalpy),sort_keys=True,indent=2)+'\n');print(checks,worst,enthalpy)
