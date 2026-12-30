from test import *
def relative_l1(q,r,m,seconds):
  # Diagnostic only: a tiny water fraction makes velocity nearly prescribed,
  # but feedback means this rotational analytic target is not an exact solution.
  U=12.;ang=U*seconds/m.radius
  exact=2e-6*(1+.85*(m.xyz[:,0]*np.cos(ang)+m.xyz[:,1]*np.sin(ang)))
  return float(m.area@abs(r[:,5]/r[:,0]-exact)/m.area.sum())
for level,sec in [(2,3*88775),(3,88775)]:
 for high in (False,True):
  d,q,r,m,p=case(level,'smooth',sec,high)
  d['approx_constant_rotation_L1']=relative_l1(q,r,m,sec)
  print(json.dumps(d,allow_nan=False),flush=True)
# Time refinement on same active heterogeneous saturated scenario.
seq=[]
for cap in (120,60,30,15):
 d,q,r,m,p=case(1,'cloud',3600,True,cap);seq.append(r)
s=lambda v:quantities(v,p)
for i in range(len(seq)-1):
 a,b=seq[i],seq[i+1];x,y=s(a),s(b);dif={k:float(np.sqrt(np.mean((x[j]-y[j])**2))) for k,j in [('T',2),('velocity',1),('vapour',5),('water',4)]}
 print(json.dumps(dict(dt_pair=[120/2**i,60/2**i],rms=dif)),flush=True)
