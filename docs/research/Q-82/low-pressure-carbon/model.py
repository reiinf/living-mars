"""Independent Zheng 1997 low-pressure Henry correlation and Q76 finite paths.
Neither source empirically covers the exact IX pressure/temperature combination.
"""
from pathlib import Path
import csv,math,sys,importlib.util
from collections import defaultdict
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;P=HERE.parents[1]
s=importlib.util.spec_from_file_location('q82_actual_q76',P/'Q-76/carbon-warm/model.py');q=importlib.util.module_from_spec(s);sys.modules[s.name]=q;s.loader.exec_module(q)
R=q.R;b=q.b;HD=q.henry;MW=.01801528
ROWS=tuple(tuple(map(float,r)) for r in list(csv.reader((HERE/'zheng-table3.csv').open()))[1:])
# independent geometric pair means; temperature actual, not rounded nominal
NODES={}
for x in sorted(set(r[0] for r in ROWS)):
 groups=defaultdict(list)
 for r in ROWS:
  if r[0]==x:groups[round(r[1])].append(r)
 NODES[x]={k:(sum(r[1] for r in g)/len(g),math.exp(sum(math.log(r[4]) for r in g)/len(g))) for k,g in groups.items()}
def molality(x):return x/(1-x)/MW
def profile(T,x):
 # strict 5.04–34.93°C intersection, use precise nodal T. No extrapolation.
 t0,h0=NODES[x][278];t1,h1=NODES[x][308]
 f=(1/T-1/t0)/(1/t1-1/t0)
 if not 0<=f<=1:raise ValueError('Zheng thermal interpolation support')
 return math.log(h0)*(1-f)+math.log(h1)*f
def zheng(T,m):
 if not 278.19<=T<=308.08 or not 0<=m<=3:raise ValueError('Zheng warm trace support')
 ms=[molality(x) for x in NODES];xs=list(NODES)
 i=next(i for i,v in enumerate(ms) if v>=m)
 h=profile(T,xs[i]) if i==0 else (lambda f:profile(T,xs[i-1])*(1-f)+profile(T,xs[i])*f)((m-ms[i-1])/(ms[i]-ms[i-1]))
 # H defined fugacity per salt-free x; dilute x≈m_CO2*MW.
 return math.exp(-h)/(MW*1e6)
def law(name,scale=1.):
 if name not in ('HD','Zheng') or not math.isfinite(scale) or scale<=0:raise ValueError('law')
 return (lambda T,m:scale*(HD(T,m) if name=='HD' else zheng(T,m)))
def equilibrium(a,G,K):
 s=q.check_label(a,G)
 if G+a.D==0:return a,G
 N=G+a.D;inert=a.I-G
 def candidate(D):
  c=q.replace(a,D=D,I=inert+N-D);z=c.state()
  if not z['w']>0 or not 0<=z['m']<=3:raise ValueError('warm wet trace bracket')
  p=(N-D)*R*(z['t']+b.T0)/z['Vg'];
  if not 0<=p<=101325 or z['p']>101325:raise ValueError('low-pressure branch only')
  k=K(z['t']+b.T0,z['m'])
  return D-k*p*z['w'],c
 upper=min(N,.019*a.W)
 if candidate(upper)[0]<0:raise ValueError('trace bound')
 D=brentq(lambda d:candidate(d)[0],0.,upper,xtol=1e-16);err,c=candidate(D)
 if abs(err)>1e-12:raise ValueError('root residual')
 q.check_label(c,N-D);return c,N-D
def step(ns,G,gas,liquid,dt,K):
 # Actual Q76 carrier and liquid pair; only equilibrium law is changed explicitly.
 if len(ns)!=2 or len(G)!=2 or not math.isfinite(dt) or dt<=0 or (gas.a,gas.b)!=(0,1) or (liquid.a,liquid.b)!=(0,1):raise ValueError('ordered pair')
 a,c=ns;ga,gc=G
 x,y,gx,gy,r=q.labeled_gas_pair(a,c,ga,gc,gas,dt)
 x,gx=equilibrium(x,gx,K);y,gy=equilibrium(y,gy,K)
 x,y,l=q.labeled_liquid_pair(x,y,gx,gy,liquid,dt)
 x,gx=equilibrium(x,gx,K);y,gy=equilibrium(y,gy,K)
 return [x,y],[gx,gy],r,l
