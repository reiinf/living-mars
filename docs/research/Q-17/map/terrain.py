#!/usr/bin/env python3
"""Independent 16ppd MOLA vs coarse pressure; terrain-normal illumination *only* a separate diagnostic."""
import argparse, json, math
from pathlib import Path
import numpy as np
from reduce import stat, weights, sha
from fetch import check_label
HERE=Path(__file__).resolve().parent
PPD=16
# PDS cylindrical reference sphere for the MEGDR raster; no areoid-refraction correction.
R=3396000.
def normals(z,counts,lat,step):
    good=counts>0; mid=good[1:-1]
    direct=mid & good[:-2] & good[2:] & np.roll(mid,1,axis=1) & np.roll(mid,-1,axis=1)
    h=z[1:-1].astype(float)
    east=(np.roll(h,-1,axis=1)-np.roll(h,1,axis=1))/(2*R*step*np.cos(lat))
    north=(z[:-2].astype(float)-z[2:].astype(float))/(2*R*step)
    return east,north,direct
def direct_ratio(e,n,lat,delta,steps):
    # Irradiance on the facet, projected onto horizontal land area.
    # Restrict to Sun above local flat tangent horizon: no cast shadows / lateral energy exchange.
    t=np.zeros(e.shape);h=np.zeros((e.shape[0],1))
    dec=math.radians(delta);sd,cd=math.sin(dec),math.cos(dec)
    cf,sf=np.cos(lat),np.sin(lat)
    for k in range(steps):
        ha=2*math.pi*((k+.5)/steps-.5)
        ez=-cd*math.sin(ha);nz=sd*cf-cd*sf*math.cos(ha);uz=sd*sf+cd*cf*math.cos(ha)
        t+=np.where(uz>0,np.maximum(0.,uz-e*ez-n*nz),0.)
        h+=np.maximum(uz,0)
    return np.divide(t,h,out=np.zeros_like(t),where=h>0),h>0
def run(table,cache,terrain):
    def load(n):
        info=terrain[n];b=(cache/(n+'.img.slice')).read_bytes();lbl=(cache/(n+'.lbl')).read_bytes();check_label(lbl,n,info)
        if sha(b)!=info['slice_sha256'] or sha(lbl)!=info['label_sha256']:raise ValueError(n+' sha')
        return np.frombuffer(b,dtype='>i2').reshape(PPD*10+2,360*PPD)
    z=load('megt90n000eb');counts=load('megc90n000eb')
    if (counts<0).any():raise ValueError('bad source count')
    lats=np.deg2rad(-50.-(np.arange(PPD*10)+.5)/PPD)[:,None]
    e,n,direct=normals(z,counts,lats,math.radians(1/PPD));w=weights(PPD);h=z[1:-1].astype(float);ok=counts[1:-1]>0
    slope=np.rad2deg(np.arctan(np.hypot(n,e))); rows=[]
    for lo in [-60,-55]:
        i=(-50-lo-5)*PPD;bn=slice(i,i+5*PPD); pp=np.exp(-h[bn]/10300.)
        filledMean=stat(pp,w[bn])['mean']; filledWgt=[]
        for j in range(12):
            col=slice(j*30*PPD,(j+1)*30*PPD); aok=ok[bn,col]; gg=direct[bn,col];wg=w[bn]
            ec=e[bn,col];nc=n[bn,col]
            pressure=stat(pp[:,col]/filledMean,wg)['mean']; filledWgt.append(pressure)
            old=table[(lo,j*30)]; bm=stat(h[bn,col],wg,aok); wm=stat(h[bn,col],wg)
            entry=dict(id=old['id'],nativeMeasuredElevation=bm,normalizedPressureUsingFullNativeGrid=pressure,meanElevationUsingFullNativeGridM=wm['mean'],nativeMinusQ16fullMapElevationM=wm['mean']-old['zMeanM'],nativeMinusQ16PressureFactor=pressure-old['pFactorRelative'],directFivePixelSlopeDeg=stat(slope[bn,col],wg,gg))
            opt={}
            for name,delta in {'northSummerLs90':25.19,'equinox':0.,'southSummerLs270':-25.19}.items():
                ratio,day=direct_ratio(ec,nc,lats[bn],delta,192);mask=gg&day
                pv,_=direct_ratio(ec,nc,lats[bn],delta,96)
                sb=stat(ratio,wg,mask)
                illum=sb['mean']
                # 'meanLocalRatio' averages local ratios, not a sector radiant-power closure.
                opt[name]=dict(meanLocalRatio=illum,p10p50p90=sb['p10p50p90'],meanDifference192vs96=illum-stat(pv,wg,mask)['mean'] if illum is not None else None)
            entry['beamGeometryByDeclination']=opt
            rows.append(entry)
        if abs(sum(filledWgt)/12-1)>2e-12:raise AssertionError('pressure normalization')
    return dict(schema='q17-mola-16ppd-slope-diagnostic-v1',role='resolution/terrain sensitivity ONLY; not the canonical Q16 pressure, an energy source, an insolation correction, a frost probability or a heat measurement',radiusM=R,angularStepDeg=1/16,angularStencilExtentDeg=2/16,requireFiveObservedCellsForSlope=True,beamSolarDeclinationsDeg=dict(northSummerLs90=25.19,equinox=0,southSummerLs270=-25.19),beamNotes='192 midpoints of hour angle; simple tangent plane above flat horizon, no atmosphere, terrain-cast shadow, inter-facet exchange or frost feedback. Ratio of daily facet to flat energy per horizontal area at each local latitude, not globally closed projected irradiance. Full-grid native elevation & p are only a labeled same-product control (include PDS interpolation when counts=0); nativeMeasuredElevation and slope exclude it.',sectors=rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('cache',type=Path);p.add_argument('out',type=Path);a=p.parse_args();rows=json.loads((HERE/'sectors.json').read_text())['sectors']
    t=run({(r['lat'][0],r['lonEast'][0]):r for r in rows},a.cache,json.loads((HERE/'sources.json').read_text())['terrain'])
    a.out.write_text(json.dumps(t,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
