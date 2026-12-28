#!/usr/bin/env python3
"""Independent numerical check of original 0.5° PQ19 array geometry and full-sector masks.
No external source bytes written. Primary retrieval is not a veneer measurement.
"""
import argparse,hashlib,json,math,statistics
from pathlib import Path
import numpy as np

def verify(cache,record):
    info=json.loads(record.read_text())
    for k,v in info['sourceHashes'].items():
        raw=(cache/k).read_bytes();assert hashlib.sha256(raw).hexdigest()==v['sha256'] and hashlib.md5(raw).hexdigest()==v['md5']
    D=np.loadtxt(cache/'d_m.ascii');I=np.loadtxt(cache/'TI_SI.ascii');lat=np.loadtxt(cache/'Lat.ascii');lon=np.loadtxt(cache/'Lon.ascii')
    assert D.shape==I.shape==(360,720)
    maxima={};global_stats={'supported':0.,'censored':0.,'unknown':0.,'area':0.};N=0
    def compare(key,a,b):
        if a is None or b is None:assert a==b;return
        e=abs(a-b);maxima[key]=max(maxima.get(key,0),e)
        assert e<5e-10,(key,a,b,e)
    # Independently integrate native angular cells in Python loops using sin bounds.
    for sec in info['sectors']:
        lo,hi=sec['lat'];e,f=sec['lonEast'];s=sec['pq19'];count={'valid':0,'censored':0,'unknown':0};area={k:0. for k in count};dweighted=iweighted=0.;th={x:0. for x in s['depthThresholds']};above50=near=0.;joint={};
        for j,y in enumerate(lat):
            if not lo<=y<hi:continue
            wy=math.sin(math.radians(y+.25))-math.sin(math.radians(y-.25))
            for k,x in enumerate(lon):
                if not e<=x<f:continue
                w=wy*math.radians(.5);d=D[j,k];iv=I[j,k]
                key='unknown' if d<0 or iv<=0 else ('valid' if (d<.79 and 20<=iv<=450) else 'censored')
                count[key]+=1;area[key]+=w
                if key=='unknown':continue
                if d>=.79:near+=w
                if key!='valid':continue
                dweighted+=d*w;iweighted+=iv*w
                for z in th:
                    if d<float(z):th[z]+=w
                if d>=.5:above50+=w
                b=(next((a,b) for a,b in zip(info['depthEdgesM'],info['depthEdgesM'][1:]) if a<=d<b),next((a,b) for a,b in zip(info['upperInertiaEdges'],info['upperInertiaEdges'][1:]) if a<=iv<b));old=joint.get(b,[0.,0.,0.,0]);joint[b]=[old[0]+w,old[1]+d*w,old[2]+iv*w,old[3]+1]
        total=sum(area.values());N+=sum(count.values())
        compare('area',total/(4*math.pi),sec['globalAreaFraction']);compare('support',area['valid']/total,s['supportFraction']);compare('censored',area['censored']/total,s['censoredFraction']);compare('unknown',area['unknown']/total,s['unknownFraction']);assert s['cells']==count['valid']
        compare('near',near/total,s['nearUpperBoundFraction']);compare('above50',above50/total,s['validButWeakDepthAbove50cmFraction']);compare('dmean',dweighted/area['valid'] if area['valid'] else None,s['depthMeanM']);compare('imean',iweighted/area['valid'] if area['valid'] else None,s['upperInertiaMean'])
        for z,amt in th.items():
            compare('depthThresholdFull',amt/total,s['depthThresholds'][z]['validAreaBelowFraction']);compare('depthThresholdValid',amt/area['valid'] if area['valid'] else None,s['depthThresholds'][z]['withinValidAreaFraction'])
        assert len(joint)==len(s['bins'])
        for b in s['bins']:
            j=joint[(tuple(b['depthEdgesM']),tuple(b['inertiaEdges']))];compare('jointArea',j[0]/total,b['areaFraction']);compare('jointD',j[1]/j[0],b['depthM']);compare('jointI',j[2]/j[0],b['upperInertia']);assert j[3]==b['n']
        if sec['dryVeneerDepthM'] is not None:raise AssertionError('invented geometric dry veneer')
        global_stats['supported']+=area['valid'];global_stats['censored']+=area['censored'];global_stats['unknown']+=area['unknown'];global_stats['area']+=total
    return {'sectors':len(info['sectors']),'nativePixels':N,'maximumDifferences':maxima,'beltAreaFractions':{k:v/global_stats['area'] for k,v in global_stats.items() if k!='area'},'rawPinned':True}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cache',type=Path);p.add_argument('record',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(verify(a.cache,a.record),indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
