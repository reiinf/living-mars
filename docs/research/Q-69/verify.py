"""Independent finite source brackets/energy and exact dynamic-vs-full topology."""
from model import *
import json,random
r=random.Random(69);checks=0;worst={}
def ck(x):
    global checks
    assert x;checks+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
# 400 random unequal tanks: independently derive source feasible transfer and energy.
for k in range(400):
    z=r.uniform(0,20);A=10**r.uniform(-1,2);B=10**r.uniform(-1,2);old=10**r.uniform(-3,3);v0=10**r.uniform(-3,3);request=10**r.uniform(-3,4);bed=r.uniform(-5,25)
    g=q48.Grid(np.array([[0.,z]]),np.array([[1.,B]]),[1.],1.);v=np.array([0.,v0]);d=Donor(1,bed,A,old)
    Hs=bed+old/A;Hr=z+v0/B
    expected=max(0.,min(old,request,(Hs-Hr)/(1/A+1/B),(Hs-max(z,bed))*A))
    remaining,q=inject(g,v,d,old,request)
    x=old-remaining;y=v[1]-v0
    err(x,expected,2e-12*max(1.,expected),'source cap');err(x,y,1e-12*max(1.,x),'source mass')
    ck(x>=0 and x<=old and x<=request and remaining>=0)
    if x>0:ck(Hs>Hr and Hs>max(z,bed));ck(bed+remaining/A>=z+v[1]/B-1e-10*max(1.,abs(Hs),abs(Hr)))
    before=bed*old+.5*old*old/A+z*v0+.5*v0*v0/B;after=bed*remaining+.5*remaining*remaining/A+z*v[1]+.5*v[1]*v[1]/B
    ck(after<=before+1e-10*max(1.,abs(before)));err(before-after,q['source_diss_m4'],1e-10*max(1.,abs(before)),'source PE')
    ck(q['source_diss_m4']>=-1e-9*max(1.,abs(before)))
def led(a,V):
    err(max(abs(x['global_stock_residual_m3'])for x in a['rows']),0.,1e-11*max(1.,V),'global stock')
    err(max(abs(x['PE_residual_J'])for x in a['rows']),0.,1e-6*max(1.,V),'global PE')
    ck(np.all(a['final']>=0));ck(all(x>=0 for x in a['donor_final']))
    ck(all(x['source_diss_J']>=-1e-8 for x in a['rows']))
def pairs(g,v,donors,pulses,duration,dt):
    s=Routing(g,v,donors);a=s.run(pulses,duration_s=duration,dt_s=dt,record=3,mode='full');b=s.run(pulses,duration_s=duration,dt_s=dt,record=3,mode='dynamic')
    ck(np.array_equal(a['final'],b['final']));ck(a['events']==b['events']);ck(a['donor_final']==b['donor_final']);ck(a['steps']==b['steps'])
    ck(a['face_visits']>=b['face_visits']);ck([x['time_s']for x in a['rows']]==[x['time_s']for x in b['rows']])
    for x in pulses:ck(any(y['time_s']==x.time_s for y in b['events']))
    led(a,float(np.sum(v))+sum(x.volume_m3 for x in donors));led(b,float(np.sum(v))+sum(x.volume_m3 for x in donors))
    return s,a,b
synth={}
# Perched source behind ridge: static bound excludes every face; dynamically activate
# only actual adjacent downhill recipient, no transfer through 10m ridge.
g=q48.Grid.rectangular(np.array([[0.,10.,5.,4.]]));v=np.array([[1.,0.,0.,0.]])
don=[Donor(2,8.,1.,2.)];p=[Pulse(.3,0,1.5),Pulse(1.7,0,10.)]
s,a,b=pairs(g,v,don,p,10.,.13);c=s.run(p,duration_s=10.,dt_s=.13,record=3,mode='static-negative-control')
ck(b['final'][0,0]==1 and b['final'][0,1]==0 and b['final'][0,3]>0);ck(c['final'][0,3]==0 and c['final'][0,2]>b['final'][0,2]);ck(b['rebuild_count']>=1);ck(b['donor_final']==[0.])
synth['perched']={'dynamic':b['final'].tolist(),'static_invalid':c['final'].tolist(),'events':b['events'],'faces':b['face_history']}
# Completely dry with source, plus pulse exactly final time: no subsequent flow at last deposit.
g=q48.Grid.rectangular(np.array([[0.,1.,2.]]));v=np.zeros((1,3));don=[Donor(2,5.,1.,1.)]
s,a,b=pairs(g,v,don,[Pulse(.25,0,.4),Pulse(1.,0,10.)],1.,.09)
ck(b['initial_retained_faces']==0 and b['rebuild_count']>=1);ck(b['donor_final']==[0.]);ck(b['final'][0,1]>0);ck(b['events'][-1]['time_s']==1.)
synth['dry']={'dynamic':b['final'].tolist(),'events':b['events'],'faces':b['face_history']}
# Opposing too-low donor head, no debit; same-time ordered arrivals.
g=q48.Grid.rectangular(np.array([[0.,0.]]));v=np.array([[2.,0.]])
don=[Donor(0,0.,1.,.1),Donor(1,3.,1.,1.),Donor(1,3.,1.,2.)]
p=[Pulse(.1,0,1.),Pulse(.1,1,.5),Pulse(.1,2,.7)]
s,a,b=pairs(g,v,don,p,1.,.07);ck(b['events'][0]['debit_m3']==0.);ck([x['donor']for x in b['events']]==[0,1,2])
synth['same_time']={'dynamic':b['final'].tolist(),'events':b['events']}
# Random full/pruned grid with arbitrary event times and heterogeneous areas.
for k in range(35):
    rows,cols=3,4;z=np.array([[r.uniform(0,5)for _ in range(cols)]for _ in range(rows)]);A=np.array([[r.uniform(.5,4)for _ in range(cols)]for _ in range(rows)])
    g=q48.Grid(z,A,[1.,1.4,1.7],1.2);v=np.zeros_like(z)
    for j in (r.randrange(v.size),r.randrange(v.size)):v.ravel()[j]=r.uniform(.1,3)
    donor=[]
    for j in (r.randrange(v.size),r.randrange(v.size)):
        donor.append(Donor(j,float(g.z[j])+r.uniform(-.5,2),r.uniform(.2,2),r.uniform(.1,4)))
    p=[Pulse(0.,0,.2),Pulse(.37,0,1.),Pulse(1.26,1,1.7),Pulse(1.26,0,1.),Pulse(2.4,1,9.)]
    pairs(g,v,donor,p,3.,.2)
# Guard cases and source at invalid cell.
g=q48.Grid.rectangular(np.array([[0.,0.]]),valid=np.array([[True,False]]));v=[[0.,0.]]
for f in [lambda:Donor(-1,1.,1.,1.),lambda:Donor(0,1.,0.,1.),lambda:Donor(0,1.,1.,-1.),lambda:Donor(0,float('nan'),1.,1.),lambda:Pulse(-1.,0,1.),lambda:Pulse(0.,0,-1.),lambda:Routing(g,v,[Donor(1,1.,1.,1.)]),lambda:Routing(g,v,[Donor(0,1.,1.,1.)]).run([Pulse(1.,1,1.)]),lambda:Routing(g,v).run([Pulse(1.,0,1.)]),lambda:Routing(g,v,[Donor(0,1.,1.,1.)]).run([Pulse(2.,0,1.)],duration_s=1.),lambda:Routing(g,v,[Donor(0,1.,1.,1.)],mobile=False).run([Pulse(0.,0,1.)]),lambda:Routing(g,v).run(dt_s=0.),lambda:Routing(g,v).run(duration_s=-1.),lambda:Routing(g,v).run(mode='invalid')]:
    try:f()
    except ValueError:ck(True)
    else:ck(False)
# Inactive liquid phase stays frozen; no scheduled release.
x=Routing(g,[[1.,0.]],mobile=False).run(duration_s=1.,dt_s=.1);ck(x['final'][0,0]==1.)
# Direct helper rejects malformed state/source request, and callback must be callable.
g=q48.Grid.rectangular(np.array([[0.,0.]]));d=Donor(0,1.,1.,1.)
for f in [lambda:inject(g,np.zeros(1),d,1.,1.),lambda:inject(g,np.zeros(2,dtype=np.float32),d,1.,1.),lambda:inject(g,np.zeros(2),d,2.,1.),lambda:inject(g,np.zeros(2),d,1.,float('nan')),lambda:Routing(g,[[1.,0.]]).run(duration_s=0.,onProgress=1)]:
    try:f()
    except ValueError:ck(True)
    else:ck(False)
ss=Routing(g,[[1.,0.]])
def callback(row):row['global_stock_residual_m3']=999.
ck(ss.run(duration_s=0.,onProgress=callback)['rows'][0]['global_stock_residual_m3']==0.)
res=dict(assertions=checks,random_source_pairs=400,random_grids=35,worst_absolute=worst,synthetics=synth)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(checks,worst)
