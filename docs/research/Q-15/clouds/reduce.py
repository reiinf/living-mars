"""One fixed 4h MCS DDR V6.2 segment, no climate-wide inference.
Opacity per km integrated only between valid adjacent vertical retrieval levels.
Layer boundaries bottom->top: pressure fractions [1,.75,.5,.25,0].
"""
import csv, math, hashlib, json, statistics, sys
from pathlib import Path
src=Path(sys.argv[1])
sha=hashlib.sha256(src.read_bytes()).hexdigest()
expected='d856134f60374ffbe7f01c5487f930dc22f4c4c45fe41250c15de92f83d362f5'
if sha!=expected: raise ValueError('wrong DDR source')
def split(rows,ps,idx):
    # interpolate linearly in altitude, pressure exponentially across each interval.
    out=[0.0]*4
    edges=[1,.75,.5,.25,0]
    for a,b in zip(rows,rows[1:]):
        if int(a[0])!=0 or int(b[0])!=0:continue
        pa,pb,za,zb,ka,kb=a[1],b[1],a[12],b[12],a[idx],b[idx]
        if not (pa>pb>0 and zb>za>=0 and min(ka,kb)>=0):continue
        logs=math.log(pa/pb)
        x=lambda edge: math.log(pa/(ps*edge))/logs if edge>0 else math.inf
        for j,(top,bottom) in enumerate(zip(edges,edges[1:])):
            u=max(0,x(top));v=min(1,x(bottom))
            if v<=u: continue
            out[j]+=(zb-za)*(v-u)*(ka+(kb-ka)*(u+v)/2)
    return out
def rec(raw,levels,n):
    if len(levels)!=105:raise ValueError('profile row count')
    a=list(raw)
    v=lambda idx:float(a[idx])
    if not (v(7)==v(38)==v(39)==0 and v(43) in (0,1) and v(33)>0 and 0<v(34)<=.25*v(33) and v(30)>0 and v(29)>=max(.003,3*v(30))):return None
    ps=v(33);err=v(34);column=v(29)
    ice=split(levels,ps,8);z=sum(ice)
    if z<=0:return None
    up=(ice[2]+ice[3])/z
    # Conditional retrieval-support fraction: no filling missing near-surface.
    lo,hi=sorted([sum(x[2:])/sum(x) for x in [split(levels,ps-err,8),split(levels,ps+err,8)] if sum(x)>0])
    label='tropics' if abs(v(12))<=30 else 'southPolar' if v(12)<=-50 else 'northPolar' if v(12)>=50 else 'midlat'
    day='day' if v(10)<85 else 'night' if v(10)>95 else 'twilight'
    return dict(index=n,utc=a[2].strip().strip('"'),Ls=v(4),lat=v(12),lon=v(13),sza=v(10),region=label,light=day,psPa=ps,sigmaPsPa=err,tauIR11p9Published=column,sigmaTauIR=v(30),tauIR11p9Retrieved=ice,retrievedToReported=z/column,upperHalfOfRetrieved=up,psErrorOnlyUpperHalfRange=[lo,hi],co2Flag=v(44))
records=[];raw=None;levels=[];n=0;co2=0
for row in csv.reader(src.open()):
    if len(row)==77 and row[0].strip()=='0':
        if raw is not None:
            n+=1; co2+=int(float(raw[44])!=9);r=rec(raw,levels,n)
            if r:records.append(r)
        raw=row;levels=[]
    elif raw is not None and len(row)==15 and row[0].strip()=='0':levels.append(list(map(float,row)))
if raw is not None:
    n+=1; co2+=int(float(raw[44])!=9);r=rec(raw,levels,n)
    if r:records.append(r)
assert n==433 and co2==0
def quant(a):
    s=sorted(a); n=len(s)
    if not n:return None
    def q(p):
        x=(n-1)*p;i=int(x);j=math.ceil(x);return (j-x)*s[i]+(x-i)*s[j] if j!=i else s[i]
    return [q(.1),q(.5),q(.9)]
def summary(a):
    return {'n':len(a),'upperHalfP10MedianP90':quant([r['upperHalfOfRetrieved'] for r in a]),'retrievedToReportedP10MedianP90':quant([r['retrievedToReported'] for r in a]),'tauPublishedP10MedianP90':quant([r['tauIR11p9Published'] for r in a]),'pressureSensitivityP10MedianP90':quant([r['psErrorOnlyUpperHalfRange'][1]-r['psErrorOnlyUpperHalfRange'][0] for r in a]),'layerMedians':[statistics.median(r['tauIR11p9Retrieved'][i]/sum(r['tauIR11p9Retrieved']) for r in a) for i in range(4)] if a else None}
groups={}
for region in ['tropics','southPolar','northPolar','midlat']:
    for light in ['all','day','night']:
        a=[r for r in records if r['region']==region and (light=='all' or r['light']==light)]
        groups[region+'_'+light]={'allEligible':summary(a),'nearPublishedColumn':summary([r for r in a if .8<=r['retrievedToReported']<=1.2])}
result={'source':'MCS DDR V6.2 2008041500_DDR.TAB','sourceSHA256':sha,'sourceProfileCount':n,'co2RetrievedCount':co2,'quality':'Gqual=Rqual=P_qual=0; H2Oice_qual=0/1 column reported; 0<sigmaPs/Ps<=.25; tau>=max(.003,3 sigmaTau); no missing levels filled','layersPressureFractionsBottomToTop':[1,.75,.5,.25,0],'groups':groups,'eligibleProfiles':records}
print(json.dumps(result,indent=2,allow_nan=False))
