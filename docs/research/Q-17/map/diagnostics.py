#!/usr/bin/env python3
"""Check albedo georegistration and partial direct-coverage ranges; no fitting."""
import argparse, json, math
from pathlib import Path
import numpy as np
from reduce import stat
HERE=Path(__file__).resolve().parent
def run(rows):
 a=np.array([r['bareAlbedo'] for r in rows]).reshape((2,12));b=np.array([r['tesNumericLambert']['mean'] for r in rows]).reshape((2,12));ww=np.array([r['globalAreaFraction'] for r in rows]).reshape(2,12)
 def vals(x):
    dx=x-a;w=ww/ww.sum();aa=float((a*w).sum());xx=float((x*w).sum())
    return dict(meanTESminusOMEGA=float((w*dx).sum()),areaWeightedRMS=float(np.sqrt((dx*dx*w).sum())),areaWeightedR=float(((a-aa)*(x-xx)*w).sum()/np.sqrt(((a-aa)**2*w).sum()*((x-xx)**2*w).sum())))
 ans=dict(schema='q17-map-crosschecks-v1',albedoRegistrationProducts={'trueLabelGeometry':vals(b),'wrong180degShift':vals(np.roll(b,6,axis=1)),'wrongEastWestReflection':vals(b[:,::-1])},bands=[])
 for i in [0,1]:
    rb=rows[i*12:(i+1)*12]
    # Geometric/quality indicators; no joint source overlay for OMEGA figure table.
    def bounds(f):return [min(f(r) for r in rb),max(f(r) for r in rb)]
    ans['bands'].append(dict(latitude=rb[0]['lat'],nightCoverageMeanAcrossSectors=float(np.mean([r['night']['coverage'] for r in rb])),dayCoverageMeanAcrossSectors=float(np.mean([r['day']['coverage'] for r in rb])),nightP10minToP90max=[min(r['night']['p10p50p90'][0] for r in rb),max(r['night']['p10p50p90'][2] for r in rb)],commonSupportRange=bounds(lambda r:r['commonDayMinusNight']['coverage']),dayMinusNightCommonMeanRangeTI=bounds(lambda r:r['commonDayMinusNight']['mean']),omegaAgeNotSameAsTES=True,jointOMEGAAndNightCoverageLowerRange=bounds(lambda r:max(0,r['bareAlbedoCoverage']+r['thermalInertiaCoverage']-1)),jointOMEGAAndNightCoverageUpperRange=bounds(lambda r:min(r['bareAlbedoCoverage'],r['thermalInertiaCoverage']))))
 return ans
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('out',type=Path);args=p.parse_args()
 args.out.write_text(json.dumps(run(json.loads((HERE/'sectors.json').read_text())['sectors']),indent=2,allow_nan=False)+'\n')
