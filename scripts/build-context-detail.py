#!/usr/bin/env python3
"""Build a geographically aligned CTX local imagery pyramid, not a fictional map.

Input bounded GeoTIFF windows from the USGS Mars CTX Controlled Equatorial
Mosaics MC15 COG (native 6 m), exact verified hashes and geotransforms below.
No source GeoTIFF or global COG is bundled. GDAL, Pillow and NumPy are build-only.
Reproduce the windows with the GDAL commands recorded in the output manifest.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import subprocess
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
COG = 'https://asc-pds-services.s3.us-west-2.amazonaws.com/mosaic/Mars/Mars_MRO_CTX_Equi_Mosaics_Robbins/6mpp/MC15_6mpp.16bit.tif'
CATALOG = 'https://astrogeology.usgs.gov/search/map/mars_ctx_controlled_equatorial_mosaics'
R = 3396190.0
TILE = 1024
GUTTER = 2
DN_LO, DN_HI = -23766, -22151 # same as published 48 m observation
X0, Y0 = -878165.55419512, 507684
BASE_NATIVE_PIXELS = 8192
BASE_WIDTH_M = 49152
SOURCES = {
    'elysium-12m': {
        'file': 'elysium-12m.tif', 'sha256': '50876ec9a7f672a1be5e523394a15f97e5cdfede053d8636bf4469c4f8a045ad',
        'srcwin': [298200,211760,8192,8192], 'overview': '0', 'size':[4096,4096],
        'transform':[X0,12,0,Y0,0,-12]
    },
    'impact-6m': {
        'file': 'impact-6m.tif', 'sha256': '8abbfb43e8e764e293e2a369eebc4042ff76d75e7ba05a597b22e08e8b9edff0',
        'srcwin':[299224,213808,2048,2048], 'overview':'NONE','size':[2048,2048],
        'transform':[-872021.55419512,6,0,495396,0,-6], 'tileOrigin':[2,1] # row,column
    },
    'fracture-6m': {
        'file':'fracture-6m.tif','sha256':'89ffb5acf3526edfba30679319d4c715480c4dc7378a99f35bb67e8c28835b5e',
        'srcwin':[303320,215856,2048,2048], 'overview':'NONE','size':[2048,2048],
        'transform':[-847445.55419512,6,0,483108,0,-6],'tileOrigin':[4,5]
    }
}
def hash_file(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def verified_array(in_dir, spec):
    path=in_dir/spec['file']
    if hash_file(path)!=spec['sha256']:
        raise SystemExit('Incorrect source digest: '+str(path))
    info=json.loads(subprocess.check_output(['gdalinfo','-json',str(path)],text=True))
    assert info['size']==spec['size']
    assert all(abs(a-b)<1e-8 for a,b in zip(info['geoTransform'], spec['transform']))
    assert info['bands'][0]['type']=='Int16'
    assert info['bands'][0]['noDataValue']==-32768
    with Image.open(path) as im: a=np.asarray(im,dtype=np.int32)
    assert a.shape==(spec['size'][1],spec['size'][0])
    if np.any(a==-32768):raise SystemExit('NoData in source window '+str(path))
    stats={**spec,'bytes':path.stat().st_size,'validPixels':int(a.size),'dnMin':int(a.min()),'dnMax':int(a.max())}
    return a,stats

def stretch(a):
    return np.clip(np.rint((a.astype(np.float32)-DN_LO)*255/(DN_HI-DN_LO)),0,255).astype(np.uint8)

def build_tiles(gray,metres,row0,col0,destination,tiles,lossless=False):
    h,w=gray.shape
    assert h%TILE==0 and w%TILE==0
    level=destination/str(metres);level.mkdir(parents=True,exist_ok=True)
    for r in range(h//TILE):
        for c in range(w//TILE):
            # Real neighboring source pixels in the gutter within each
            # extracted window; at its true edge clamp. The map viewer clips
            # the gutter to the tile core, avoiding filtering seams.
            ys=np.clip(np.arange(r*TILE-GUTTER,(r+1)*TILE+GUTTER),0,h-1)
            xs=np.clip(np.arange(c*TILE-GUTTER,(c+1)*TILE+GUTTER),0,w-1)
            im=Image.fromarray(gray[np.ix_(ys,xs)])
            row,col=row0+r,col0+c;path=level/f'{row}-{col}.webp'
            opts={'format':'WEBP','method':5,'lossless':lossless,'quality':88}
            im.save(path,**opts)
            tiles.append({'metres':metres,'row':row,'column':col,
                          'file':f'{metres}/{path.name}','width':TILE+2*GUTTER,'height':TILE+2*GUTTER,
                          'bytes':path.stat().st_size,'sha256':hash_file(path),'lossless':lossless})
            print(metres,path.name,path.stat().st_size,flush=True)

def build(in_dir,dest):
    dest.mkdir(parents=True,exist_ok=True)
    a,full=verified_array(in_dir,SOURCES['elysium-12m'])
    # 24 m is a true area reduction of the verified 12 m raster, with
    # identical outer bounds. Never use the old 48 m image as a finer source.
    reduced=a.reshape(2048,2,2048,2).mean(axis=(1,3))
    tiles=[];build_tiles(stretch(reduced),24,0,0,dest,tiles)
    build_tiles(stretch(a),12,0,0,dest,tiles);del a,reduced
    stats=[full]
    for name in ['impact-6m','fracture-6m']:
        img,spec=verified_array(in_dir,SOURCES[name]);stats.append(spec)
        row,col=spec['tileOrigin'];build_tiles(stretch(img),6,row,col,dest,tiles,lossless=True)
        del img
    k=R*math.pi/180
    bounds={'west':180+X0/k,'east':180+(X0+BASE_WIDTH_M)/k,
            'north':Y0/k,'south':(Y0-BASE_WIDTH_M)/k}
    manifest={
      'schema':1,'id':'elysium-ctx-local-v2',
      'source':{'name':'Mars CTX Controlled Equatorial Mosaics MC15, USGS Astrogeology (Robbins et al., 2023)',
                'url':COG,'catalog':CATALOG,'doi':'https://doi.org/10.1029/2022EA002443',
                'copyright':'Public domain (USGS source catalog Use Constraints)',
                'nativeMetres':6,'projection':'Equirectangular Mars; central meridian 180° E, sphere 3396190 m, standard parallel 0°'},
      'bounds':bounds,'projectedWidthMetres':BASE_WIDTH_M,'projectedOrigin':[X0,Y0],
      'stretch':{'dnLow':DN_LO,'dnHigh':DN_HI,'method':'same global 48 m display stretch; clip, linear map, np.rint. Brightness, not elevation/temperature.'},
      'base':{'file':'../elysium-ctx-48m.webp','pixelMetres':48,'width':1024,'height':1024,
              'sha256':'2d0c5058f43d5015d3364519767096568894913dfcb27ed6329d3402866a7db8'},
      'rawWindows':stats,
      'levels':[{'pixelMetres':24,'width':2048,'height':2048,'grid':2,'coverage':'full area; average 2x2 actual 12 m DN'},
                {'pixelMetres':12,'width':4096,'height':4096,'grid':4,'coverage':'full area; COG overview 0'},
                {'pixelMetres':6,'width':8192,'height':8192,'grid':8,'coverage':'two 2048² native windows only; no fabricated data outside'}],
      'coreTileSize':TILE,'gutter':GUTTER,'totalTileBytes':sum(q['bytes'] for q in tiles),'tiles':tiles,
      'note':'These archival observations never contain the fictional crater or modelled events. Model positions are overlays only.'
    }
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    print('TOTAL',manifest['totalTileBytes'],'B',len(tiles),'tiles')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source_directory',type=Path)
    parser.add_argument('--destination',type=Path,default=ROOT/'assets'/'context'/'detail')
    a=parser.parse_args();build(a.source_directory,a.destination)
