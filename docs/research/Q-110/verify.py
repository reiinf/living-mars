"""Independent native area, RLE overlap, random heldout triangle and stock gates."""
from model import *
import random,hashlib,subprocess
count=0;worst={};rr=random.Random(11073)
def ck(x):
    global count
    assert x;count+=1
def close(a,b,abs_tol,name,rel_tol=0.):
    e=abs(float(a)-float(b));r=e/max(1.,abs(float(b)));worst[name]=max(worst.get(name,0.),e);assert e<=abs_tol+rel_tol*abs(float(b)),(name,a,b,e,r);ck(True)
def raw_area(lat,delta):
    # Separate center-cosine form, not the production sine-edge subtraction.
    return 2*R*R*math.radians(delta)*math.sin(math.radians(delta/2))*math.cos(math.radians(lat))
D=json.loads((HERE/'results.json').read_text());S=json.loads((HERE/'snapshot.json').read_text());raw=json.loads((REPO/'assets/ice-context/index.json').read_text());h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for p,x in D['inputs'].items():ck(h(REPO/p)==x)
ck(h(HERE/'support.npz')==D['supportSHA']);ck(subprocess.check_output(['node',str(HERE/'sample.mjs')])==(HERE/'snapshot.json').read_bytes())
with np.load(HERE/'support.npz')as f:
    # Native 2592 raw entries, missing stays NaN and mask false, geometry separately.
    for i,rec in enumerate(raw['water']['values']):
        y,x=divmod(i,72);a=raw_area(87.5-5*y,5);close(f['native_area'][y,x],a,.001,'native cell area',rel_tol=2e-14)
        if rec is None:
            ck(not f['native_observed'][y,x]);ck(math.isnan(f['native_WtFraction'][y,x]));ck(math.isnan(f['native_SigmaStat'][y,x]));ck(math.isnan(f['native_SigmaCorrection'][y,x]));continue
        ck(f['native_observed'][y,x]);close(f['native_WtFraction'][y,x],rec[0]*.01,2e-17,'native concentration');close(f['native_SigmaStat'][y,x],rec[1]*.01,2e-17,'native statistical sigma');close(f['native_SigmaCorrection'][y,x],rec[2]*.01,2e-17,'native corrected sigma')
    va=[(i,r)for i,r in enumerate(raw['water']['values'])if r is not None];a0=math.fsum(raw_area(87.5-5*(i//72),5)for i,r in va);c0=math.fsum(raw_area(87.5-5*(i//72),5)*r[0]*.01 for i,r in va)
    close(a0,D['native']['coveredAreaM2'],.1,'native covered integral');close(c0,D['native']['coefficientM2'],.03,'native WEH integral')
    close(4*math.pi*R*R,sum(raw_area(87.5-5*y,5)*72 for y in range(36)),.2,'native sphere quadrature')
    lo=math.fsum(raw_area(87.5-5*(i//72),5)*max(0.,r[0]-r[2])*.01 for i,r in va);hi=math.fsum(raw_area(87.5-5*(i//72),5)*(r[0]+r[2])*.01 for i,r in va)
    close(lo,D['native']['uncertaintyEnvelopeM2'][0],.05,'native envelope low');close(hi,D['native']['uncertaintyEnvelopeM2'][1],.05,'native envelope high')
    # Independently integrate each RLE run by intersection with native bins;
    # unlike production never unpack full polar grid or repeat masks.
    pbook=np.zeros((9,3),dtype=np.longdouble)
    for y,row in enumerate(raw['polar']['rows']):
        a=raw_area(90-(y+.5)*.25,.25);prev=0;runs=[]
        for l,h,c in zip(row[0::3],row[1::3],row[2::3]):
            if l>prev:runs.append((prev,l,0))
            runs.append((l,h,c));prev=h
        if prev<1440:runs.append((prev,1440,0))
        for l,h,c in runs:
            pbook[c,0]+=a*(h-l)
            for k in range(l//20,(h-1)//20+1):
                width=min(h,(k+1)*20)-max(l,k*20);entry=raw['water']['values'][(y//20)*72+k]
                if entry is not None:pbook[c,1]+=a*width;pbook[c,2]+=a*width*entry[0]*.01
    for k,r in enumerate(D['polargeologyOverlap']):
        close(pbook[k,0],r['areaM2'],.3,'RLE area');close(pbook[k,1],r['GRSCoveredAreaM2'],.3,'RLE observed overlap');close(pbook[k,0]-pbook[k,1],r['GRSUnknownAreaM2'],.3,'RLE unknown overlap');close(pbook[k,2],r['GRSWaterEquivalentCoefficientM2'],.03,'RLE H overlap')
        close(80*pbook[k,2],r['conditional_Q56ScaleKg'],3.,'RLE conditional overlap mass')
    ck(pbook[8,1]>0 and np.all(pbook[1:8,1]==0));close(pbook[:,0].sum(),A,1.,'RLE total area');close(pbook[:,1].sum(),a0,1.,'RLE total observed area');close(pbook[:,2].sum(),c0,.08,'RLE total WEH coefficient')
    for n in (320,1280):
        a=f[f'm{n}_area'];sa=f[f'm{n}_quadratureArea'];su=f[f'm{n}_support'];co=f[f'm{n}_coefficient'];info=D['meshes'][str(n)];
        # True second-pass native mass check; no use of model.admit to derive expected totals.
        close(np.sum(a,dtype=np.longdouble),A,1.,'mesh sphere area');close(np.sum(sa*su,dtype=np.longdouble),a0,2.,'mesh observed integral');close(np.sum(a*co,dtype=np.longdouble),c0,.1,'mesh exact coefficient')
        close(np.sum(a*su-sa*su,dtype=np.longdouble),info['coverageBiasM2'],.5,'support basis mismatch');ck(np.all(co[su==0]==0));ck(np.all((su>=0)&(su<=1)))
        for i,s in enumerate(info['scenarios']):
            W=f[f'm{n}_bank{i}'];rho,d,acc=s['density'],s['thickness'],s['accessible_fraction'];close(np.sum(W*a,dtype=np.longdouble),rho*d*acc*c0,10.,'independent conditional global stock',rel_tol=3e-15);ck(np.all(W[su==0]==0));ck(np.all(W>=0));ck(np.array_equal(W,co*rho*d*acc))
        ck(np.array_equal(f[f'm{n}_dryImport'],np.zeros(n)));controls=info['actualLineageControl'];ck(controls['Q65ArrayExact'] and controls['Q65ZeroArrayExact']);ck(all(x==0 for x in controls['Q56OneDayZeroInitialAndFinalKg']));close(controls['Q56ReproducedInitialStockKg'],80*c0,1.,'actual Q56 same lineage');
        close(sum(controls['Q56PostInstantPhasesKg'].values()),80*c0,2.,'actual Q56 projected mass');
        for x in controls['Q56HistoricalMatchedStockKg']+controls['Q65HistoricalMatchedStockKg']:close(x,80*c0,2.,'historical no additive stock')
        for x in controls.get('Q65ArchivedPartitions',[]):ck(x['maxAbsColumnErrorKgM2']<1e-14);close(x['integratedKg'],x['recordedInitialWaterKg'],2.,'archived Q65 phase split')
        for row in controls['Q65Heldout120s']:
            close(row['initialWaterKg'],row['expectedSelectedBankKg'],.1,'actual Q65 heldout initial selected bank');
            final=row['final'];total=sum(final[k]for k in ('atmosphereVaporKg','atmosphereIceKg','atmosphereLiquidKg','surfaceWaterKg'));close(total,row['initialWaterKg'],.1,'actual Q65 heldout evolved selected bank');ck(final['unknownSupportWaterKg']==0.)
            if row['frac']==0.:ck(total==0.)
        # Heldout random source points using brute full mesh normal search,
        # not the nearest KD implementation; exact canonical coordinates included.
        _,m=mesh(n);v=q53.inward(m)
        points=[(s['IX']['lat'],s['IX']['lon'])for s in D['siteComparison']]+[(math.degrees(math.asin(rr.uniform(-1,1))),rr.uniform(-180,180))for _ in range(1000)]
        for lat,lon in points:
            t,l=np.deg2rad([lat,lon]);p=np.array([math.cos(t)*math.cos(l),math.cos(t)*math.sin(l),math.sin(t)]);contains=np.flatnonzero((v@p>=-5e-14).all(axis=1));ck(len(contains)>0);ck(site_cell(lat,lon,m)==contains.min())
        for s in D['siteComparison']:
            i=s['meshes'][str(n)]['index'];ck(i==site_cell(s['IX']['lat'],s['IX']['lon'],m));close(s['meshes'][str(n)]['Q56ConditionalColumnKgM2'],f[f'm{n}_bank4'][i],1e-14,'canonical coordinate conditional value');ck(s['IX']['scenarioSupportM2']==1. and a[i]>1e10)
        # Random parameters within strictly declared scenario envelope and
        # explicit aliases share a single identity, not sum; invalid inputs fail closed.
        for _ in range(20):
            rho=rr.uniform(1200,1600);dd=rr.random();frac=rr.random();r=admit('conditional_GRS',[rr.choice(['Q53_BANK','Q56_BANK','Q65_BANK','GRS_NEAR_SURFACE_POOL'])],n,density=rho,thickness=dd,accessible_fraction=frac)
            close(np.dot(r['water'],a),rho*dd*frac*c0,4.,'heldout scenario parameters',rel_tol=3e-15);ck(np.array_equal(r['unknown'],su==0));ck(np.all(r['water'][r['unknown']]==0));ck(r['lineage']=='GRS-converted-one-bank')
# Actual IX snapshots: recompute three phase books and coverage directly from
# constants and local stocks, not the stored derived wet values.
for row in S['snapshots']:
    calc=[]
    for x in row['sites']:
        profile=x['profile'];liq=x['liquidKgM2'];total=x['iceKgM2']+liq+x['vaporKgM2'];close(total,x['initialWaterKgM2'],1e-10,'canonical local finite mass');close(x['poreRetainedKgM2']+x['exposedLiquidKgM2'],liq,1e-12,'local liquid partitions');ck(x['scenarioSupportM2']==1.);cv=min(profile['maxWetFraction'],max(0.,liq-profile['poreRetentionKgM2'])/profile['filmDepthKgM2']);close(cv,x['coverageFraction'],1e-13,'canonical local coverage');calc.append(cv)
    close(math.fsum(calc)/3,row['wetDiagnosticFraction'],2e-16,'IX equal-weight wet diagnostic');ledger=row['atmosphericStateWeightMbarEq'];ck(set(ledger.keys())=={'air','deep','bound','escaped'});ck(all(set(v)==set(S['drySpecies'])for v in ledger.values()));ck('h2o'not in S['drySpecies']);close(math.fsum(x for v in ledger.values()for x in v.values()),266.36,1e-9,'IX total dry weights')
ck(D['canonical']['physicalPlanetWetAreaM2']is None and D['canonical']['globalWaterStockKg']is None);ck(round(100*D['canonical']['wetDiagnosticFraction'],1)==52.6)
# Explicit gate negatives and all registry sources: no accidental stock from
# a physical-looking value, including GRS concentration, dry gas, metadata.
for sid in REGISTRY:
    try:admit('dry_shadow',[sid])
    except GateError:ck(True)
    else:ck(False)
    if REGISTRY[sid]['identity']!='GRS-converted-one-bank':
        try:admit('conditional_GRS',[sid],density=1600,thickness=.5,accessible_fraction=.1)
        except GateError:ck(True)
        else:ck(False)
for src,params in [([],dict(density=1600,thickness=.5,accessible_fraction=.1)),(['Q53_BANK','Q65_BANK'],dict(density=1600,thickness=.5,accessible_fraction=.1)),(['Q56_BANK','IX_LOCAL_V7_V9'],dict(density=1600,thickness=.5,accessible_fraction=.1)),(['Q56_BANK','NORTH_SHARAD_POLAR_MATERIAL'],dict(density=1600,thickness=.5,accessible_fraction=.1)),(['UNKNOWN'],dict(density=1600,thickness=.5,accessible_fraction=.1)),(['Q56_BANK'],dict()),(['Q56_BANK'],dict(density=1600,thickness=float('nan'),accessible_fraction=.1)),(['Q56_BANK'],dict(density=1199,thickness=.5,accessible_fraction=.1)),(['Q56_BANK'],dict(density=1601,thickness=.5,accessible_fraction=.1)),(['Q56_BANK'],dict(density=1600,thickness=1.0001,accessible_fraction=.1)),(['Q56_BANK'],dict(density=1600,thickness=-.1,accessible_fraction=.1)),(['Q56_BANK'],dict(density=1600,thickness=.5,accessible_fraction=1.001)),(['Q56_BANK'],dict(density=1600,thickness=.5,accessible_fraction=True)),(['Q56_BANK'],dict(density=1600,thickness=.5,accessible_fraction=-1))]:
    try:admit('conditional_GRS',src,**params)
    except GateError:ck(True)
    else:ck(False)
for n in (320.,True,1281):
    try:admit('dry_shadow',[],n)
    except GateError:ck(True)
    else:ck(False)
for mode in ('IX','canonical','real_global'):
    try:admit(mode,[])
    except GateError:ck(True)
    else:ck(False)
ck(all(D['guards'].values()))
result=dict(assertions=count,heldout_triangle_points=2000,heldout_density_thickness_availability=40,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n');print(result)
