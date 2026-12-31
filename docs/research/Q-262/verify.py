"""Independent Decimal audit of locked-browser canonical ledgers, unit/atom
conversion, finite flows and isolated alternative trajectories."""
from decimal import Decimal as D,getcontext
from pathlib import Path
import math,json,hashlib,csv,collections
getcontext().prec=60
P=Path(__file__).resolve().parent
def read(f):return json.loads((P/f).read_text(),parse_float=D)
def sha(f):return hashlib.sha256((P/f).read_bytes()).hexdigest()
M=dict(zip(('co2','n2','ar','o2','co','other'),map(D,['44.0095','28.0134','39.948','31.9988','28.0101','40'])))
K=list(M);RES=['air','deep','bound','escaped']
G=D('3.71');PI=D('3.1415926535897932384626433832795028841971693993751');R=D('3389500');AREA=4*PI*R**2
MASS_PER_EQ=100/G;NA=D('6.02214076e23');U=D('1.66053906660e-27')
CAP=D('.02');RATE=D('.015');INITGAS=D('260')
def F(x):return D(x) if not isinstance(x,D) else x
def emit(v):
    if isinstance(v,D):return float(v)
    if isinstance(v,dict):return {k:emit(x)for k,x in v.items()}
    if isinstance(v,list):return [emit(x)for x in v]
    return v
checks=0;worst=collections.defaultdict(D)
def ck(ok,n=1):
    global checks
    assert bool(ok);checks+=n
def close(a,b,tag,abs_tol=D('2e-13'),rel=D('2e-12'),scale=None):
    a=F(a);b=F(b);e=abs(a-b);worst[tag]=max(worst[tag],e)
    ck(e<=abs_tol+rel*(max(abs(a),abs(b))if scale is None else F(scale)))
def rv(r,p):return {k:F(r[p+'_'+k])for k in K}
def total(x):return sum(x.values(),D(0))
def mol(x):return sum((x[k]/M[k] for k in K),D(0))
def po2(x):return total(x)*(x['o2']/M['o2'])/mol(x)
def atoms(x):
    # moles of each represented element per square metre; bound O2 expresses
    # oxygen-derived material only, no Fe or complete oxide stock.
    m={k:x[k]*MASS_PER_EQ*1000/M[k]for k in K}
    return {'C':m['co2']+m['co'],'O':2*m['co2']+2*m['o2']+m['co'],'N':2*m['n2'],'Ar':m['ar']}
def species_total(row):return {k:sum((F(row[r+'_'+k])for r in RES),D(0))for k in K}
def escape_need(air):
    # Independent formula from published channel constants; no oxygen donor.
    channels=[('wind','co2',D('9.6e22'),M['co2']),('wind','co',D('4.7e23'),M['co']),('wind','n2',D('1.2e23'),M['n2']),('wind','ar',D('4.2e22'),M['ar']),('wind','n2',D('5.4e23'),M['n2']/2),('euv','n2',D('3.3e23'),M['n2']/2)]
    exo=R+D(200000);energy=D('4.282837e13')/exo;coll=PI*exo**2;kg_per_mbar=AREA*MASS_PER_EQ
    flux={'wind':D('.0002'),'euv':D('.002')};need={k:D(0)for k in K}
    for driver in flux:
        req=sum((fr*U*mm for source,k,fr,mm in channels if source==driver),D(0))
        cap=flux[driver]*coll/energy;scale=min(D(1),cap/req)
        for source,k,fr,mm in channels:
            if source==driver:need[k]+=fr*U*mm*scale*D(86400)/kg_per_mbar
    return {k:min(air[k],need[k])for k in K}
def main():
    report=read('result.json');ck(report['status'].startswith('PASS'));ck(report['browser']=='151.0.7922.34'and report['node']=='24.24.0'and report['playwright']=='1.62.1')
    rows=[]
    for f in report['canonicalFiles']:
        ck(sha(f['file'])==f['sha256']);a=read(f['file']);rows.extend(dict(zip(a['columns'],r))for r in a['rows'])
    ck(len(rows)==1001 and [r['day']for r in rows]==list(range(1001)));r0=rows[0];q0=F(r0['air_o2']);origin=species_total(r0);atom0=atoms(origin)
    ck(origin['other']==0 and q0<CAP);close(total(origin),D('266.36'),'genesisTotal')
    close(r0['pressure'],D('6.36'),'genesisPressure');close(r0['pO2'],D('0.008268'),'genesisPartial')
    aggregate=collections.defaultdict(D);snapshots={};ledger=[];days={0,1,7,30,60,90,120,128,177,178,200,305,306,365,730,1000}
    max_rel_atom=D(0);max_rel_species=D(0);max_q_rel=D(0)
    for d,r in enumerate(rows):
        air=rv(r,'air');deep=rv(r,'deep');bound=rv(r,'bound');esc=rv(r,'escaped');flows={p:rv(r,'flow_'+p)for p in ('degassed','bound','escaped')}
        ck(all(x>=0 for rr in (air,deep,bound,esc,*flows.values())for x in rr.values()),42)
        close(total(air),r['pressure'],'pressure');close(total(deep),r['geologyGas'],'deepGas')
        close(po2(air),r['pO2'],'partial');close(total(air)/mol(air),r['meanMolarMass'],'meanMolarMass')
        close(D(1e6)*air['o2']/M['o2']/mol(air),r['ppm'],'ppm',abs_tol=D('1e-10'))
        ss=species_total(r);aa=atoms(ss)
        for k in K:
            close(ss[k],origin[k],'speciesTotal_'+k,abs_tol=D('1e-11'))
            if origin[k]>0:max_rel_species=max(max_rel_species,abs(ss[k]-origin[k])/origin[k])
        for k in aa:
            e=abs(aa[k]-atom0[k])/atom0[k];max_rel_atom=max(max_rel_atom,e);ck(e<D('2e-12'))
        close(air['o2']+bound['o2']+deep['o2']+esc['o2'],q0,'oxygenMaterial');ck(deep['o2']==esc['o2']==0 and r['phototrophy']==0 and flows['degassed']['o2']==flows['escaped']['o2']==0)
        ck(all(bound[k]==0 and flows['bound'][k]==0 for k in K if k!='o2'))
        qexpected=q0*(1-RATE)**d;er=abs(air['o2']-qexpected)/qexpected;max_q_rel=max(max_q_rel,er);ck(er<D('2e-12'))
        ck(bound['o2']<CAP)
        if d:
            old=rows[d-1];a0=rv(old,'air');d0=rv(old,'deep');b0=rv(old,'bound');e0=rv(old,'escaped')
            # Independently derive finite source, uptake and six neutral escape channels.
            deep0=total(d0);act=(deep0/INITGAS).sqrt() if deep0 else D(0)
            req=max(D(0),(D(198)-total(a0))*D('.007')*F(r['weather']))*act
            f=min(deep0,req)/deep0 if deep0 else D(0)
            requested={k:d0[k]*f for k in K}
            for k in K:close(flows['degassed'][k],requested[k],'degasPerSpecies')
            a1={k:a0[k]+flows['degassed'][k] for k in K}
            bind=min(a1['o2']*RATE,CAP-b0['o2'],a1['o2'])
            close(flows['bound']['o2'],bind,'mineralRate',abs_tol=D('1e-25'))
            a2={k:a1[k]-flows['bound'][k]for k in K}
            need=escape_need(a2)
            for k in K:close(flows['escaped'][k],need[k],'escapeChannels',abs_tol=D('1e-24'),rel=D('3e-13'))
            for k in K:
                close(deep[k],d0[k]-flows['degassed'][k],'dailyDeep')
                close(bound[k],b0[k]+flows['bound'][k],'dailyBound')
                ca=F(r['carry_air_'+k])-F(old['carry_air_'+k]);ce=F(r['carry_escaped_'+k])-F(old['carry_escaped_'+k])
                close(air[k],a2[k]-flows['escaped'][k]+ca,'dailyAir')
                close(esc[k],e0[k]+flows['escaped'][k]+ce,'dailyEscaped',abs_tol=D('1e-23'))
            close(r['grossDegasEq'],total(flows['degassed']),'grossDegas');close(r['grossBoundEq'],total(flows['bound']),'grossBound');close(r['grossEscapeEq'],total(flows['escaped']),'grossEscape')
            # Separate changes in actual pO2 from mass transfer, composition and non-O2 escape.
            p0=po2(a0);p1=po2(a1);p2=po2(a2);a3={k:a2[k]-flows['escaped'][k]for k in K};p3=po2(a3)
            close(r['o2PartialMixing'],p1-p0,'pMixing',abs_tol=D('1e-16'))
            close(r['o2PartialBinding'],p2-p1,'pBinding',abs_tol=D('1e-16'))
            close(r['o2PartialEscapeOther'],p3-p2,'pEscapeOther',abs_tol=D('1e-23'),rel=D('3e-12'))
            close(F(r['pO2'])-F(old['pO2']),F(r['o2PartialMixing'])+F(r['o2PartialBinding'])+F(r['o2PartialEscapeOther']),'pNetClosure',abs_tol=D('2e-16'))
            close(F(r['pressure'])-F(old['pressure']),total(flows['degassed'])-total(flows['bound'])-total(flows['escaped']),'pressureNetClosure')
        aggregate['degasO2']+=flows['degassed']['o2'];aggregate['boundO2']+=flows['bound']['o2'];aggregate['escapeO2']+=flows['escaped']['o2'];aggregate['bioO2']+=F(r['phototrophy'])
        aggregate['pMix']+=F(r['o2PartialMixing']);aggregate['pBind']+=F(r['o2PartialBinding']);aggregate['pOtherEscape']+=F(r['o2PartialEscapeOther'])
        aggregate['allGasDegas']+=F(r['grossDegasEq']);aggregate['allGasEscape']+=F(r['grossEscapeEq'])
        keep=dict(air,o2=q0);ppmKeep=D(1e6)*(q0/M['o2'])/mol(keep)
        a=dict(day=d,pressure=F(r['pressure']),temp=F(r['temp']),pO2=F(r['pO2']),ppm=F(r['ppm']),o2WeightEq=air['o2'],boundO2Eq=bound['o2'],fractionInitialO2=air['o2']/q0,capacityUsed=bound['o2']/CAP,o2KgM2=air['o2']*MASS_PER_EQ,o2PlanetKg=air['o2']*MASS_PER_EQ*AREA,boundO2KgM2=bound['o2']*MASS_PER_EQ,boundO2PlanetKg=bound['o2']*MASS_PER_EQ*AREA,boundTodayEq=flows['bound']['o2'],boundTodayKgM2=flows['bound']['o2']*MASS_PER_EQ,boundTodayPlanetKg=flows['bound']['o2']*MASS_PER_EQ*AREA,mixingPartialToday=F(r['o2PartialMixing']),bindingPartialToday=F(r['o2PartialBinding']),otherEscapePartialToday=F(r['o2PartialEscapeOther']),degasO2TodayEq=flows['degassed']['o2'],directO2EscapeTodayEq=flows['escaped']['o2'],ppmIfInitialO2RetainedActualOtherGas=ppmKeep,moleShareFactor=F(r['ppm'])/F(r0['ppm']),nonO2DilutionFactor=mol(rv(r0,'air'))/mol(air))
        ledger.append(a)
        if d in days:
            snapshots[str(d)]={**a,'cumulative':dict(aggregate),'airO2AtomCountM2':air['o2']*MASS_PER_EQ*1000/M['o2']*2*NA,'boundO2AtomCountM2':bound['o2']*MASS_PER_EQ*1000/M['o2']*2*NA,'illustrativeFeOEquivalentKgM2':bound['o2']*MASS_PER_EQ*(4*D('71.844')/M['o2'])}
    # Fractional observer: independent interpolate stocks, not O2 partial.
    obs=report['now'];d=report['completedDay'];f=F(report['age'])-d
    old=rows[d];new=rows[d+1];mid={k:F(old['air_'+k])+(F(new['air_'+k])-F(old['air_'+k]))*f for k in K}
    close(total(mid),obs['pressure'],'fractionalPressure');close(po2(mid),obs['oxygenMbar'],'fractionalPoxygen');close(D(1e6)*mid['o2']/M['o2']/mol(mid),obs['ppm'],'fractionalPPM',abs_tol=D('1e-8'))
    for k in K:close(mid[k],obs['atmosphere']['state']['air'][k],'fractionalAir')
    # Independent one-day ledger identity and exact plotted rounded zero.
    firstZero=next(r['day']for r in rows if F(r['ppm'])<D('.5'))
    ck(firstZero==report['firstMainOxygenRoundedZeroDay'])
    # Counterfactuals: validate rate/cap exactly independent; no extra O2 sources.
    alt={}
    for mode,c in report['alternatives'].items():
        file=c['file'];ck(sha(file['file'])==file['sha256']);a=read(file['file']);ar=[dict(zip(a['columns'],rr))for rr in a['rows']]
        ck(len(ar)==1001)
        rate={'zero-mineral-uptake':D(0),'half-rate':D('.0075'),'half-opening-capacity':RATE}[mode]
        cap={'half-opening-capacity':q0/2}.get(mode,CAP)
        for d,r in enumerate(ar):
            q=F(r['airO2']);b=F(r['boundO2']);ck(q>=0 and b>=0 and F(r['escapedO2'])==F(r['deepO2'])==F(r['living'])==0);close(q+b,q0,'alternativeOxygenConservation',abs_tol=D('1e-16'))
            if d:
                o=ar[d-1];up=min(F(o['airO2'])*rate,max(D(0),cap-F(o['boundO2'])),F(o['airO2']))
                close(q,F(o['airO2'])-up,'alternativeRate',abs_tol=D('1e-16'))
                close(b,F(o['boundO2'])+up,'alternativeBound',abs_tol=D('1e-16'))
            if d in days:close(r['pO2']*D(1e6)/r['pressure'],r['ppm'],'alternativeUnits',abs_tol=D('1e-10'))
        sat=next((r['day']for r in ar if abs(F(r['boundO2'])-cap)<D('1e-15')),None)
        alt[mode]={'rate':rate,'capacityEq':cap,'capacitySaturationDay':sat,'day177':ar[177],'day178':ar[178],'day365':ar[365],'day1000':ar[1000],'atObservation':c['atObservation']}
    # compact analytical ledger for reading; original exact browser rows separate.
    with (P/'oxygen-ledger.csv').open('w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=list(ledger[0]));writer.writeheader()
        for row in ledger:writer.writerow({k:str(float(v))if isinstance(v,D) else v for k,v in row.items()})
    ck((P/'oxygen-ledger.csv').stat().st_size<900000)
    out={'status':'PASS independently checked units, finite flows, elemental oxygen/material balance, alternatives','checks':checks,'days':len(rows),'maxAbsoluteResiduals':dict(worst),'maxRelativeSpeciesConservation':max_rel_species,'maxRelativeTrackedAtomConservation':max_rel_atom,'maxRelativeO2ExponentialError':max_q_rel,'massKgPerM2PerMbarEq':MASS_PER_EQ,'marsAreaM2':AREA,'planetKgPerMbarEq':MASS_PER_EQ*AREA,'initialO2Eq':q0,'capacityMultipleInitialO2':CAP/q0,'halfLifeModelDays':math.log(.5)/math.log(.985),'halfLifeRealDaysAt30':math.log(.5)/math.log(.985)/30,'firstRoundedZeroMainMetricDay':firstZero,'snapshots':snapshots,'observation':{'utc':report['observationUtc'],'age':report['age'],'pressure':obs['pressure'],'temp':obs['temp'],'pO2':obs['oxygenMbar'],'ppm':obs['ppm'],'qO2':mid['o2'],'o2KgM2':mid['o2']*MASS_PER_EQ,'fractionInitialMass':mid['o2']/q0,'actualUI':report['actualCauseView']},'alternatives':alt,'ledgerSHA':sha('oxygen-ledger.csv'),'notes':'Tracked atom closure only for explicit species including O2-equivalent bound material; no complete mineral chemistry or carbon/water photochemistry claim.'}
    (P/'verification.json').write_text(json.dumps(emit(out),indent=2,allow_nan=False)+'\n');print({k:v for k,v in emit(out).items()if k not in ('snapshots','alternatives','maxAbsoluteResiduals')},flush=True)
if __name__=='__main__':main()
