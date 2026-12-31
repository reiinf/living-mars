"""Independent raw archive replay checks; held-out direct vs memo and gate adversaries."""
import json,hashlib,math,random
from pathlib import Path
import numpy as np
import cache as c
import coarsen as cc
m=c.m;q=m.q
HERE=Path(__file__).resolve().parent
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
check_count=0;worst={}
def ck(x,desc):
    global check_count
    assert x,desc;check_count+=1
def bit(x):
    return np.asarray(x,dtype='<f8').tobytes()
def eq_exact(a,b,k):
    ck(np.shape(a)==np.shape(b) and bit(a)==bit(b),k)
def err(a,b,tol,k):
    d=float(abs(a-b));worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,a,b,tol))
def output_equal(out,ref):
    ck(len(out)==len(ref),'tuple shape')
    for a,b in zip(out,ref):
        ck(type(a) is type(b),'scalar type')
        eq_exact(a,b,'exact scalar phase output')
D=json.loads((HERE/'results.json').read_text());ref=json.loads((c.Q100/'results.json').read_text())
for name,h in D['Q100_archive_hashes'].items():ck(sha(c.Q100/name)==h,'Q100 dependency')
for name,h in D['dependency_hashes'].items():ck(sha(c.Q100.parents[1]/name)==h,'actual operator hash')
for k,f in [('reference_sha','reference.npz'),('remap_reference_sha','remap-reference.npz')]:ck(sha(HERE/f)==D[k],'file SHA')
for name in ('reference.npz','remap-reference.npz'):
    with np.load(HERE/name) as a,np.load(c.Q100/name)as b:
        ck(set(a.files)==set(b.files),'archive keys')
        for k in a.files:
            ck(a[k].dtype==b[k].dtype and a[k].shape==b[k].shape and a[k].tobytes()==b[k].tobytes(),(name,k))
ck(len(D['cases'])==20,'all cases')
for n,r in D['cases'].items():
    b=ref['cases'][n]
    for k in ('rows','events','regrids','field_sha','phase_calls','face_visits','max_error','initial'):ck(r[k]==b[k],(n,k))
    for k in ('thermal','air'):
        z=r['memo'][k]
        ck(z['calls']==z['hits']+z['misses']+z['bypasses'],'requests partition')
        ck(z['peak']<=r['memo']['capacity_per_operator'],'bounded records')
        ck(z['peak']==min(z['misses'],r['memo']['capacity_per_operator']) and z['evictions']==max(0,z['misses']-r['memo']['capacity_per_operator']),'actual FIFO')
    ck(r['memo']['thermal']['calls']+r['memo']['air']['calls']==b['phase_calls'],'actual outer requests')
B=json.loads((HERE/'benchmark.json').read_text())
ck(B['results_sha']==sha(HERE/'results.json') and B['cache_sha']==sha(HERE/'cache.py'),'timing archive')
for name,r in B['measured'].items():
    ck(name.endswith('_adaptive') and len(r['direct'])==len(r['exact'])==3,'matched repeat')
    for meth in ('direct','exact'):
        for row in r[meth]:
            ck(min(row[n]for n in ('cpu_s','solver_cpu_s','wall_s'))>0,'positive timing')
            if meth=='exact':ck(row['memo']==D['cases'][name]['memo'],'deterministic hit counts')
        for n in ('cpu_s','solver_cpu_s','wall_s'):err(np.median([x[n]for x in r[meth]]),B['median'][name][meth][n],1e-14,'median')
    err(B['median'][name]['exact']['cpu_s']/B['median'][name]['direct']['cpu_s'],B['median'][name]['exact_direct_cpu_ratio'],1e-14,'CPU ratio')
# Every floating argument and access flag is part of bit key, including
# T-implicit energy, geometry A, gas Vg/Md, oldv and gravity.
base=tuple(float(i+1)for i in range(8))
for i in range(len(base)):
    alt=list(base);alt[i]=math.nextafter(alt[i],math.inf)
    ck(c.key(base,True)!=c.key(tuple(alt),True),('one ULP',i))
ck(c.key(base,True)!=c.key(base,False),'access')
ck(c.key((0.,))!=c.key((-0.,)),'signed zero')
ck(c.key((0.,))!=c.key((np.float64(0.),)),'scalar kind')
ck(c.key((float('inf'),)) is None and c.key((float('nan'),)) is None and c.key((1,))is None,'unsupported bypass')
# Held-out states: new geometry, gravity, mixture, dry/wet, access.
rng=np.random.default_rng(1063)
thermal=[];air=[]
for i in range(160):
    T=float(rng.uniform(180.,302.));W=float(rng.uniform(.0001,.9))if i%3 else 0.
    C=float(rng.uniform(40.,2000.));A=float(rng.uniform(.01,2.));g=float(rng.uniform(1.3,9.7))
    L=W if T>m.TM else 0.;I=W-L
    E=I*float(np.interp(T,q.q51.TICE,q.q51.HICE))+L*float(np.interp(T,q.q51.TLIQ,q.q51.HLIQ))+C*(T-m.TM)+m.q.q80.hydro(L,A,g)
    if i%7==0:
        L=W*.37;I=W-L
        E=I*q.HI+L*q.HL+m.q.q80.hydro(L,A,g)
    a=tuple(np.float64(y)for y in (W,E,C,A,g))
    thermal.append((a,c.ORIGINAL_THERMAL(*a)))
    Vg=float(rng.uniform(.1,15.));Md=float(rng.uniform(.01,1.));W=float(rng.uniform(.001,.7));access=i%2==0
    if access:
        E,oldv,_,_,_,_,_=q.candidate(T,W,C,A,Vg,Md,g)
    else:
        oldv=W*.23;L=(W-oldv)if T>m.TM else 0.;I=W-oldv-L
        E=I*float(np.interp(T,q.q51.TICE,q.q51.HICE))+L*float(np.interp(T,q.q51.TLIQ,q.q51.HLIQ))+(C+Md*q.CVD)*(T-m.TM)+oldv*q.uv(T)+m.q.q80.hydro(L,A,g)
    a=tuple(np.float64(y)for y in(W,E,C,A,Vg,Md,oldv))+(access,np.float64(g))
    air.append((a,c.ORIGINAL_AIR(*a)))
with c.exact_memo(4096) as mem:
    for _ in range(2):
        for a,b in thermal:output_equal(m.q.q80.phase(*a),b)
        for a,b in air:output_equal(m.q.phase(*a),b)
    ck(mem.count[0]['hits']>=len(thermal) and mem.count[1]['hits']==len(air),'heldout hits including sealed nested phase')
    # Failed input validation still fails every time, invalid access bypasses.
    badt=(np.float64(-1.),)+thermal[0][0][1:]
    bada=air[0][0][:7]+(np.bool_(True),)+air[0][0][8:]
    for fn,a in ((m.q.q80.phase,badt),(m.q.phase,bada)):
        for _ in range(2):
            try:fn(*a)
            except ValueError:ck(True,'original rejects invalid')
            else:raise AssertionError('invalid cached')
    heldout_memo=mem.stats()
ck(m.q.phase is c.ORIGINAL_AIR and m.q.q80.phase is c.ORIGINAL_THERMAL,'restoration')
try:
    with c.exact_memo(2) as mem:
        for i in [0,1,0,2,0]:
            a,b=thermal[i];output_equal(m.q.q80.phase(*a),b)
        ck(mem.count[0]['hits']==1 and mem.count[0]['peak']==2 and mem.count[0]['evictions']==2,'bounded FIFO')
        raise RuntimeError('sentinel')
except RuntimeError as e:ck(str(e)=='sentinel','scope exception')
ck(m.q.phase is c.ORIGINAL_AIR and m.q.q80.phase is c.ORIGINAL_THERMAL,'restoration after exception')
# Independent gate accounting on exact old/new raw remap snapshots: reconstruct
# each aligned group, adjacency from physical shared segments; no use of merge.
C=json.loads((HERE/'coarsen.json').read_text());ach={k:0 for k in C['actual_totals']}
for row in C['actual_snapshots']:
    name,i,stage=row['case'],row['event'],row['stage'];v=ref['cases'][name];event=v['regrids'][i]
    rect=np.array(event[stage+'_rect']);zrow=np.load(c.Q100/'remap-reference.npz')
    pre=f'{name}_{i}_{stage}_';A=zrow[pre+'area'];z=zrow[pre+'z'];shape=(round(1/v['dx']),round(2/v['dx']));split=shape[1]//2
    mapping=np.full(shape,-1)
    for j,(x0,x1,y0,y1) in enumerate(rect):mapping[y0:y1,x0:x1]=j
    src=mapping[tuple(v['source_ij'])];neighbors=[set()for _ in rect]
    for axis in (0,1):
        for y in range(shape[0]-(axis==0)):
            for x in range(shape[1]-(axis==1)):
                a,b=int(mapping[y,x]),int(mapping[y+(axis==0),x+(axis==1)])
                if a!=b:neighbors[a].add(b);neighbors[b].add(a)
    F={k:zrow[pre+k]for k in cc.EXT+cc.INT}
    counts={k:0 for k in ach}
    for y in range(0,shape[0]-1,2):
        for x in range(0,shape[1]-1,2):
            if x<split<x+2:continue
            ids=set(mapping[y:y+2,x:x+2].ravel())
            if len(ids)!=4 or any((rect[j,1]-rect[j,0])*(rect[j,3]-rect[j,2])!=1 for j in ids):continue
            counts['complete_groups']+=1
            if any(len({bit(a[j]) for j in ids})!=1 for a in (*F.values(),A,z)):
                counts['nonuniform_groups']+=1;continue
            counts['uniform_groups']+=1
            halo=ids.union(*(neighbors[j]for j in ids))
            if src in halo or any(F['I'][j]!=0 or F['L'][j]!=0 for j in halo):counts['rejected_active_or_source']+=1
            else:counts['dormant_accepted']+=1
    zrow.close()
    for k,v in counts.items():ck(v==row[k],(name,i,stage,k));ach[k]+=v
ck(ach==C['actual_totals'] and ach['dormant_accepted']==0,'no accepted actual wet-front merges')
with np.load(HERE/'coarsen-reference.npz')as r:
    for v in C['controlled']:
        mode=v['mode'];mf=r[mode+'_fine_mapping'];mc=r[mode+'_merged_mapping']
        count=np.bincount(mc.ravel())
        for k in cc.EXT:
            a=r[mode+'_fine_'+k][mf];b=(r[mode+'_merged_'+k]/count)[mc]
            eq_exact(a,b,'actual dormant dynamics')
            err(a.sum(),b.sum(),1e-12,'global dormant stocks')
        eq_exact(r[mode+'_fine_T'][mf],r[mode+'_merged_T'][mc],'actual T')
        ck(v['fine_face_visits']>v['merged_face_visits'] and v['fine_phase_calls']>v['merged_phase_calls'],'actual native reduced work')
        for group in ('fine_rows','merged_rows'):
            ck(v[group][-1]['cross_water_signed']==0.,'no flow')
            for row in v[group]:err(row['total_error'],0.,1e-6,'controlled E')
(HERE/'verification.json').write_text(json.dumps(dict(assertions=check_count,worst=worst,heldout=heldout_memo,actual_coarsen_counts=ach),indent=2,sort_keys=True,allow_nan=False)+'\n')
print(check_count,worst,heldout_memo,ach)
