#!/usr/bin/env python3
"""Package the ImageGen fictional crater as a geographically bounded RGBA layer.

This never edits the observed CTX mosaic, its tiles, or the simulation. The
original generated PNG is a build input, not a runtime asset. See manifest for
its digest and the precise reference imagery/prompt; no generated elevation.
"""
from pathlib import Path
import argparse, hashlib, json, math
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
GENERATED_SHA='09b134aa4d25f5f4cf00d3781267ca49b13091ddf450e4a3e4648491353681a8'
SIZE=1254
WEST,EAST=165.18481593516637,166.01403990515246
SOUTH,NORTH=7.735712186801288,8.564936156787367
LAT,LON=8.30,165.40
CROP_KM=49.152;PATCH_KM=24.0
CX=(LON-WEST)/(EAST-WEST);CY=(NORTH-LAT)/(NORTH-SOUTH)
SPAN=PATCH_KM/CROP_KM
BOUNDS=dict(left=CX-SPAN/2,top=CY-SPAN/2,right=CX+SPAN/2,bottom=CY+SPAN/2)
PROMPT=("Use case: compositing, a fictional photorealistic Mars orbiter image layer for a browser planet simulation. FIRST input is the real north-up black-and-white CTX map of a 24 x 24 km study region on Mars; edit this image in-place with one entirely invented fresh-ish impact crater. SECOND image is only the existing fictional crater morphology and exact location reference: make this crater realistically detailed in the first image rather than using second image's colors or smoothness. The crater's exact center is the square image center (50% x,50% y); its circular raised outer rim must occupy exactly HALF of the frame width and height: rim from roughly 25% to 75% x, 25% to 75% y. Only this one new feature. Complex 12km crater with naturally irregular circular raised rim, layered/terraced collapsed slopes, slightly textured subdued flat bed, small realistic central uplift, mottled ejecta and restrained ragged rays blending into the plains. Not an enormous dark pit, not a volcanic cone. Close-up realistic NASA MRO CTX grayscale aerial orthorectified photograph, directly overhead looking straight down in true map projection, not an oblique angle. Match existing terrain's contrast, subtle roughness, tiny impact marks and illumination from west-northwest, east-southeast cast shadows. Preserve first reference map alignment and original terrain landmarks beyond a radius of 35% frame width especially large hills at top right, bottom right; the only altered land is an organically blended crater and proximal ejecta. Keep square format and original crop; absolutely NO text, colored elements, border, vignette, labels, pin, frame, scale, clouds, atmosphere, geology cross section. This is purely fictional visualization, not an observed new crater: photographic integration, realistic morphology, not stylized render. Render highly detailed at the highest native generation resolution available.")

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def alpha_mask(size=SIZE):
    p=(np.arange(size,dtype=np.float64)+.5)/size-.5
    x,y=np.meshgrid(p,p);r=np.hypot(x,y);angle=np.arctan2(y,x)
    # Full opacity includes the nominal rim (~0.25 of the image width);
    # an irregular, smooth feather limits the fictional proximal ejecta.
    start=.273
    end=.392+.012*np.sin(5*angle+.4)+.007*np.sin(9*angle-.7)+.004*np.sin(13*angle+.8)
    t=np.clip((r-start)/(end-start),0,1)
    alpha=np.rint(255*(1-t*t*(3-2*t))).astype(np.uint8)
    assert np.all(alpha[r>=.415]==0)
    assert np.all(alpha[r<=start]==255)
    assert not np.any(alpha[[0,-1],:]) and not np.any(alpha[:,[0,-1]])
    return alpha,r

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('generated',type=Path,help='Exact archived ImageGen result (1254² PNG, hash pinned)')
    ap.add_argument('--out',type=Path,default=ROOT/'assets/context/scenario')
    args=ap.parse_args();d=args.out;d.mkdir(parents=True,exist_ok=True)
    assert sha(args.generated)==GENERATED_SHA,'ImageGen input digest differs'
    with Image.open(args.generated) as im:
        assert im.size==(SIZE,SIZE)
        tone=np.asarray(im.convert('L'),dtype=np.uint8)
    a,r=alpha_mask();rgba=np.stack((tone,tone,tone,a),axis=-1)
    output=d/'impact-art-v1.webp'
    Image.fromarray(rgba,'RGBA').save(output,format='WEBP',lossless=True,method=6,exact=True)
    with Image.open(output) as im:
        saved=np.asarray(im.convert('RGBA'));assert np.array_equal(saved[:,:,3],a)
        assert np.array_equal(saved[a>0,:3],rgba[a>0,:3])
    # A true zero-alpha border preserves all observed pixels at any scale.
    geo=dict(west=WEST+BOUNDS['left']*(EAST-WEST),east=WEST+BOUNDS['right']*(EAST-WEST),
             north=NORTH-BOUNDS['top']*(NORTH-SOUTH),south=NORTH-BOUNDS['bottom']*(NORTH-SOUTH))
    meta={
      'schema':1,'id':'impact-art-v1','kind':'fictional-ai-art-overlay',
      'image':{'file':output.name,'width':SIZE,'height':SIZE,'format':'WebP RGBA lossless','bytes':output.stat().st_size,'sha256':sha(output),'projectedArtPixelMetres':PATCH_KM*1000/SIZE},
      'placement':{'center':{'lat':LAT,'lon':LON},'nominalDiameterKm':12,'pixelRimDiameterApprox':SIZE/2,'projectedWidthKm':PATCH_KM,'normalizedCenter':{'x':CX,'y':CY},'normalizedBounds':BOUNDS,'geographicBounds':geo,'projection':'same as ELYSIUM_CTX, simple cylindrical north-up'},
      'alpha':{'opaqueRadiusKm':PATCH_KM*.273,'maxRadiusKm':PATCH_KM*.415,'nonzeroPixels':int(np.count_nonzero(a)),'opaquePixels':int(np.count_nonzero(a==255)),'maxActualNonzeroRadiusKm':float(r[a>0].max()*PATCH_KM),'outsideAlpha':0,'feather':'smoothstep with bounded angular variation'},
      'provenance':{'generator':'OpenAI built-in ImageGen, reference image edit','generatedPngSha256':GENERATED_SHA,'generatedPngBytes':args.generated.stat().st_size,'referenceOneSha256':'e62dd6129085a810ad20578a47fc06a139b512d85b620a542bf1dde9224a5599','referenceOne':'Exact 24 km square at model point, CTX MC15 real 12 m crop resampled to 1024², existing display stretch DN -23766..-22151','referenceTwoSha256':'8abd648e34878b68d1978b05117df49b2e1f2746032f99cd82c5c4878bee3f58','referenceTwo':'Existing procedural 12 km visual model (0.7.x), 24 km center crop resized to 1024², morphology only','originalCtxSource':'https://astrogeology.usgs.gov/search/map/mars_ctx_controlled_equatorial_mosaics','originalCtxDoi':'https://doi.org/10.1029/2022EA002443','realRasterLicense':'Public domain (USGS source)','prompt':PROMPT},
      'limitations':['Art is not observed CTX, height, composition, or a new impact event.','Center and nominal scale are registered; crater rim shape and illumination are artistically generated, not measured.','Art pixel spacing is not a scientific image resolution.','There is no generated fracture or change to simulation, real tiles or existing archival source.']}
    mf=d/'manifest.json';mf.write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'asset':str(output),'bytes':output.stat().st_size,'sha256':sha(output),'manifest':str(mf),'manifestSha256':sha(mf),'alpha':meta['alpha'],'geographicBounds':geo},indent=2))

if __name__=='__main__':main()
