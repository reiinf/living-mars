#!/usr/bin/env python3
"""Build a compact observation-only ice context from pinned actual USGS/NASA files.

Inputs are deliberately separate from model stock files. Requires GDAL, Pillow, NumPy.
Raw source files are downloaded outside the repo (see Q-03 card) and digest checked.
"""
import argparse, collections, hashlib, json, math, subprocess, tempfile
from pathlib import Path
import numpy as np
from PIL import Image

GEOL_HASH='a05633174da2d85dd9b1647b5d7c77d29d74d937912497dd5d7d8e628d3ee746'
WATER_HASH='5cec0d637755ddb7a451f58d7b24b6fb34f081e3391b40cdfca5410200da0236'
LABEL_HASH='1333eef6d604f45af7e9e9f2899e5586b7747b13ad746a389d83ab1adbcf7000'
GEOL_QUERY='https://services.arcgis.com/nzS0F0zdNLvs7nc8/ArcGIS/rest/services/Mars_Geology_feature_layer/FeatureServer/0/query?where=Unit%20IN%20%28%27lApc%27%2C%27Apu%27%2C%27Ap%27%2C%27Hpu%27%2C%27Hp%27%2C%27Hpe%27%2C%27ANa%27%29&outFields=OBJECTID%2CUnit%2CUnitDesc%2CSphArea_km&returnGeometry=true&outSR=104971&f=json'
BASE='https://pds-geosciences.wustl.edu/ody/ody-m-grs-5-elements-v1/odgm_xxxx/data/smoothed/'
CODES={'Apu':3,'Ap':4,'Hp':5,'Hpu':6,'Hpe':7,'ANa':8}
EXPECTED_COUNTS={'lApc':2,'Apu':5,'Ap':1,'Hp':9,'Hpu':1,'Hpe':8,'ANa':17}
EXPECTED_TIFF_COUNTS=[880521,40859,11889,69971,4924,19935,1149,5233,2319]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verified(path,digest):
    if sha(path)!=digest: raise ValueError(f'Unexpected bytes: {path.name}. Inspect source before any rebuild.')

def get_code(f):
    a=f['attributes']
    if a['Unit']=='lApc':
        lats=[p[1] for ring in f['geometry']['rings'] for p in ring]
        if max(lats)<0: return 2
        if min(lats)>0: return 1
        raise ValueError('Residual cap polygon crosses equator')
    return CODES[a['Unit']]

def build_geology(source):
    verified(source,GEOL_HASH)
    vector=json.loads(source.read_text())
    features=vector['features']
    if vector['spatialReference']['wkid']!=104971 or vector.get('exceededTransferLimit') or len(features)!=43:
        raise ValueError('Unexpected CRS or incomplete feature query')
    if collections.Counter(f['attributes']['Unit'] for f in features)!=EXPECTED_COUNTS:
        raise ValueError('Unexpected unit coverage')
    if len(set(f['attributes']['OBJECTID'] for f in features))!=43: raise ValueError('Duplicate IDs')
    vector['fields'].append({'name':'ice_code','alias':'ice_code','type':'esriFieldTypeInteger'})
    areas=collections.Counter()
    for f in features:
        c=get_code(f); f['attributes']['ice_code']=c
        areas[c]+=f['attributes']['SphArea_km']
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp); js=tmp/'polygons.json'; tif=tmp/'grid.tif'
        js.write_text(json.dumps(vector))
        subprocess.run(['gdal_rasterize','-q','-a','ice_code','-ot','Byte','-te','-180','-90','180','90',
                        '-tr','0.25','0.25','-init','0','-a_nodata','0',str(js),str(tif)],check=True)
        a=np.array(Image.open(tif),dtype=np.uint8)
    if a.shape!=(720,1440): raise ValueError('Unexpected raster dimensions')
    counts=np.bincount(a.ravel(),minlength=9).tolist()
    if counts!=EXPECTED_TIFF_COUNTS: raise ValueError(f'Unexpected raster counts: {counts}')
    # Check area as a QA safeguard for seam-split polygons, especially polar caps.
    # This is a geometric check; never use area as a mass inventory.
    lats=90-np.arange(721)*.25
    areas_per_cell=3396.19**2*math.radians(.25)*(-np.diff(np.sin(np.radians(lats))))
    geo_areas={}
    for c in range(1,9):
        raster_area=float(((a==c)*areas_per_cell[:,None]).sum())
        if abs(raster_area/areas[c]-1)>.01: raise ValueError(f'Area discrepancy for code {c}')
        geo_areas[str(c)]={'polygonKm2':round(areas[c],3),'rasterCellKm2':round(raster_area,3)}
    # Compact row RLE: omitted segments are not classified by these selected units.
    rle=[]
    for row in a:
        start,end,c=0,0,int(row[0]); runs=[]
        for end in range(1,1441):
            if end==1440 or int(row[end])!=c:
                if c: runs.extend((start,end,c))
                if end<1440: start,c=end,int(row[end])
        rle.append(runs)
    return {
        'width':1440,'height':720,'cellDeg':.25,'west':-180,'north':90,'rows':rle,
        'counts':counts,'areaCheck':geo_areas,
        'source':{'id':'USGS SIM3292 (2014), selected ice-related geologic units',
                  'url':'https://doi.org/10.3133/sim3292','dataUrl':GEOL_QUERY,
                  'legend':'https://pubs.usgs.gov/sim/3292/pdf/sim3292_dmu_with_locality_images.pdf',
                  'sha256':GEOL_HASH,'rawBytes':source.stat().st_size,
                  'license':'USGS-authored public domain; Tanaka et al. (2014); no endorsement',
                  'projection':'ESRI:104971 Mars_2000_(Sphere), east longitude, planetocentric, R=3396190 m',
                  'mapScale':'1:20,000,000','featureCount':43,'unitCounts':EXPECTED_COUNTS,
                  'note':'Selected mapped geologic units, not an instantaneous frost map or mass data. Rasterized by cell centre; borders approximate.'}
    }

def build_water(tab,label):
    verified(tab,WATER_HASH);verified(label,LABEL_HASH)
    if 'PRODUCT_ID                     = "H2O_SR_5X5"' not in label.read_text():
        raise ValueError('Wrong label')
    grid=[None]*2592
    seen=set()
    for line in tab.read_text().splitlines():
        lat,lon,v,sigma,sigma_cf=map(float,line.split())
        r=int((87.5-lat)/5); c=int(((lon+180)%360)//5)
        if not (0<=r<36 and 0<=c<72 and abs(lat-(87.5-r*5))<1e-8 and
                abs(((lon+180)%360)-(c*5+2.5))<1e-8):
            raise ValueError('Unexpected cell coordinates')
        i=r*72+c
        if i in seen: raise ValueError('Duplicate water cell')
        seen.add(i)
        vals=[v,sigma,sigma_cf]
        if vals==[9999.999]*3: continue
        if any(not (0<=x<=100) for x in vals): raise ValueError('Unexpected water data')
        grid[i]=vals
    if len(seen)!=2592 or sum(x is not None for x in grid)!=1508: raise ValueError('Unexpected coverage')
    return {'width':72,'height':36,'cellDeg':5,'smoothingDeg':10,'west':-180,'north':90,
            'values':grid,'validCells':1508,'source':{
                'id':'NASA PDS ODY-M-GRS-5-ELEMENTS-V1.0, H2O_SR_5X5 product v2.0',
                'url':'https://doi.org/10.17189/1519480',
                'dataUrl':BASE+'h2o_sr_5x5.tab','labelUrl':BASE+'h2o_sr_5x5.lbl',
                'sha256':WATER_HASH,'labelSha256':LABEL_HASH,'rawBytes':tab.stat().st_size,
                'license':'NASA-led mission data CC0 absent restriction; credit Boynton / NASA PDS GRS',
                'start':'2002-06-04','end':'2005-04-03',
                'note':'Corrected and CO2-frost-free H2O concentration (equivalent water from H), weight percent; 10 degree boxcar of raw 2 degree map rebinned to 5 degree cells; polar missing values 9999.999 -> null; not water-ice detection, not current model mass.',
                'sourceProjection':'Mars areocentric, east longitude 0..360 (GRS IAU convention), north-up reindex -180..180',
                'columns':['H2O concentration wt%','sigma wt percentage points','sigma with correction factors wt percentage points']
            }}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('geology',type=Path);parser.add_argument('tab',type=Path);parser.add_argument('label',type=Path)
    parser.add_argument('--destination',type=Path,default=Path(__file__).resolve().parents[1]/'assets/ice-context/index.json')
    args=parser.parse_args()
    payload={'schema':1,'polar':build_geology(args.geology),'water':build_water(args.tab,args.label)}
    args.destination.parent.mkdir(parents=True,exist_ok=True)
    args.destination.write_text(json.dumps(payload,ensure_ascii=False,separators=(',',':'))+'\n')
    print(args.destination,args.destination.stat().st_size,sha(args.destination))
if __name__=='__main__':main()
