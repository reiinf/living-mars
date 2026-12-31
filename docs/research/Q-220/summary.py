"""Summarize actual carrier and conditional source paths on exact common horizon."""
from pathlib import Path
import math,json
import numpy as np
P=Path(__file__).resolve().parent
def main():
    a=json.load(open(P/'carrier.json'));carrier={};path={}
    for mode in ('coarse','refined'):
        r=json.load(open(P.parent/'Q-192'/f'{mode}.json'));carrier[mode]=dict(steps=len(r['steps']),end=r['accepted'],release=math.fsum(s['phaseEvents']['releasedCount'] for s in r['steps']),groundKg=r['steps'][-1]['settled'],airIce=r['steps'][-1]['airIce'])
    carrier['fine']=dict(steps=len(a['steps']),end=a['accepted'],release=math.fsum(v['release']for v in a['steps']),groundKg=math.fsum(v['arrival']for v in a['steps']),airIce=a['steps'][-1]['airIce'],cpu=math.fsum(v['CPU']for v in a['steps']),wall=math.fsum(v['wall']for v in a['steps']),allActivation=math.fsum(v['activation']for v in a['steps']))
    for mode,end in [('coarse',1),('refined',2),('fine',4)]:
        rr=json.load(open(P/f'{mode}.json'));r=rr[-1];b=np.load(P/r['bank']);path[mode]=dict(steps=len(rr),complete=len(rr)==end,end=24400+sum(r1['dt']for r1 in rr),released=r['cumulativeRelease'],targetRelease=r['targetRelease'],targetActive=r['targetActive'],targetGround=r['targetGround'],targetInitial=float(b['initial'][895]),backgroundReleased=r['cumulativeRelease']-r['targetRelease'],groundKg=math.fsum(v['groundKg']for v in rr),airIce=r['activeMantleKg'],maxPackets=max(v['output']for v in rr),maxRawPaths=max(v['unmergedPaths']for v in rr),maxPhaseVars=max(v['phase']['groups']for v in rr),maxOriginResidual=max(v['allOriginResidual']for v in rr),maxWaterCorrection=max(v['bulkCorrection']['maxLayerWaterDelta']for v in rr),maxEnergyCorrection=max(v['bulkCorrection']['maxLayerEnergyDelta']for v in rr),maxPressureCorrection=max(v['bulkCorrection']['maxPressureChangePa']for v in rr),finalTracePackets=r['tracePackets'])
    if path['fine']['complete']:
        for k,r in path.items():
            r['relativeReleaseVsCoarse']=r['released']/path['coarse']['released']-1
            r['backgroundRelativeVsCoarse']=r['backgroundReleased']/path['coarse']['backgroundReleased']-1
        # Compare atmosphere counts only at equal durations. A branch whose last positive
        # mantle lies near a root may yield a discontinuous count; no smooth interpolation.
        rows=[]
        for mode in path:
            rr=json.load(open(P/f'{mode}.json'));r=rr[-1];z=np.concatenate([np.load(P/n)['rows']for n in r['files']]);e=z[(z[:,0]==74)&(z[:,1]==1)&(z[:,2]==895)]
            rows.append(dict(mode=mode,positiveAtEnd=int(np.count_nonzero(e[:,8]>0)),remainingMantle=math.fsum(e[:,7]),remainingCount=math.fsum(e[:,8]),latestReleaseCount=math.fsum(e[:,6]-e[:,8]),largestRemainingPacketMantle=float(np.max(e[:,7],initial=0.))))
    else:rows=[]
    target={}
    for mode in ('coarse','refined','fine'):
        p=P/'target'/f'{mode}.json'
        if not p.exists():continue
        rr=json.load(open(p));r=rr[-1];b=np.load(P/'target'/r['bank']);z=np.concatenate([np.load(P/'target'/n)['rows']for n in r['files']]);e=z[(z[:,0]==74)&(z[:,1]==1)&(z[:,2]==895)]
        target[mode]=dict(steps=len(rr),targetRelease=r['targetRelease'],targetActive=r['targetActive'],targetGround=r['targetGround'],targetInitial=float(b['initial'][895]),backgroundReleased=r['cumulativeRelease']-r['targetRelease'],residentMantle=math.fsum(e[:,7]),residentCount=math.fsum(e[:,8]),residentPositivePackets=int(np.count_nonzero(e[:,8]>0)),stageTargetReleased=[x['targetRelease'] for x in rr],maxOriginResidual=max(x['allOriginResidual']for x in rr))
    out=dict(carrier=carrier,sourcePaths=path,dominantResidentEndpoint=rows,protectedTargetPaths=target,scope='actual carrier plus frozen-coefficient finite source path; not coupled optics/drag/pressure work; no IX')
    (P/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
