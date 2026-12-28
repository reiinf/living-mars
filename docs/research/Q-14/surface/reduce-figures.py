#!/usr/bin/env python3
"""Coarse numerical statistics from AUTHOR-PUBLISHED figure legends (not native raster). No figure images redistributed."""
import argparse, hashlib, io, json, math, sys
from pathlib import Path
import urllib.request
import fitz
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree
from scipy.ndimage import binary_dilation
URL='https://arxiv.org/pdf/1407.2831v2'
PDF_SHA='bb26015995729531126d7b2b8277726cc0b53779da5eb7e04cde78ecc55b6285'
IMAGE_SHA={29:'4a0c7b972357a30f807d4ad09c30e66313cc597fabc954846555ba0696cce51d',58:'a3d91c99153a5bd57505213c460b9f0e6fc0db9d6c31298dc5340e49e11116fb'}
sha=lambda x: hashlib.sha256(x).hexdigest()
def readfig(doc,xref,shape):
    z=doc.extract_image(xref)['image']; assert sha(z)==IMAGE_SHA[xref]
    p=np.asarray(Image.open(io.BytesIO(z)).convert('RGB'),dtype=np.float64); assert p.shape==shape
    return p
# Both figures use equirectangular east-positive 180..540° (=180..180 wrap), 60N..60S.
# Map border measured against labeled ticks, to <1 source pixel; fixed across runs.
# Ignore 1 pixel of boundary for georegistration and JPEG bleed, count excluded area as unknown.
def coords():
    # Full geometric pixel cells, intersection with 5°x30° bins computed exactly below.
    X0,X1,Y0,Y1=59.,915.,11.,297.
    y=np.arange(12,297);x=np.arange(60,914)
    t0=60-(y-Y0)*120/(Y1-Y0);t1=60-(y+1-Y0)*120/(Y1-Y0)
    l0=180+(x-X0)*360/(X1-X0);l1=180+(x+1-X0)*360/(X1-X0)
    return t0,t1,l0,l1

def fig3(p):
    # grayscale color legend ticks at y44..273; 0.35 at top, 0.08 bottom.
    # Exclude painted tick rules ±3 px; fit linear g->A against the sampled legend.
    ys=np.arange(45,273); gray=np.median(p[ys,33:41],axis=(1,2)); good=np.ones(len(ys),bool)
    for t in (81.5,120,158.5,197,235.5):good&=abs(ys-t)>3
    A=.35-(ys-44.)/229.*.27
    coef=np.polyfit(gray[good],A[good],1);err=A[good]-np.polyval(coef,gray[good])
    rgb=p[12:297,60:914];g=rgb.mean(axis=2);v=np.polyval(coef,g)
    # White/black saturation may represent gaps, clipped bright/dark ground or JPEG halo,
    # impossible to disambiguate by plot; never turn those into valid data.
    # Main threshold 5..245, sensitivity slightly stricter/permissive; no interpolation.
    masks={'main':(g>5)&(g<245),'strict':(g>10)&(g<235),'permissive':(g>2)&(g<250)}
    masks['noWhiteHalo']=masks['main']&~binary_dilation(g>=245,iterations=1)
    for k in masks:masks[k]&=(v>.08)&(v<.35)&((rgb.max(2)-rgb.min(2))<4)
    return v,masks,{'aPerGray':float(coef[0]),'intercept':float(coef[1]),'legendRMSE':float(np.sqrt(np.mean(err**2))),'legendMaxAbs':float(np.max(abs(err))),'sourceReportedCoverageWithin60N60S':.985,'highQualityCoverage':.965,'legendCrop':[33,45,41,273], 'mapBounds':[59,11,915,297]}

def fig9(p):
    # pre-GDS map above: color scale 0.35..0.08. White gaps and near-black ambiguous
    # endpoints are masked. Threshold in RGB units predeclared; not chosen by TES score.
    ys=np.arange(190,418);rgb=np.median(p[ys,27:37,:],axis=1);good=np.ones(len(ys),bool)
    for t in (227,265,303.5,342,380):good&=abs(ys-t)>3
    A=np.linspace(.08,.35,271);yy=418-(A-.08)/.27*228;colors=np.column_stack([np.interp(yy,ys[good],rgb[good,k]) for k in range(3)])
    tile=p[12:297,60:914,:];q=tile.reshape(-1,3)
    tr=cKDTree(colors);distance,idx=tr.query(q,k=1);v=A[idx].reshape(tile.shape[:2]);dist=distance.reshape(v.shape)
    # Independent nearby color ambiguity criterion: reject if alternate A values more
    # than 0.035 apart are consistent within +15 RGB units of minimum brightness error.
    # Chunk to limit RAM. Require real nonwhite color and avoid ambiguous saturated ends.
    ambiguous=np.zeros(len(q),bool)
    for off in range(0,len(q),4096):
        u=q[off:off+4096];d=np.linalg.norm(u[:,None,:]-colors[None,:,:],axis=2);s=(d<=np.sqrt(distance[off:off+len(u)]**2+15**2)[:,None]);
        mn=np.min(np.where(s,A[None,:],np.inf),axis=1);mx=np.max(np.where(s,A[None,:],-np.inf),axis=1);ambiguous[off:off+len(u)]=(mx-mn)>.035
    white=tile.min(2)>180;nonwhite=~binary_dilation(white,iterations=1)
    valid=nonwhite&(tile.max(2)>25)&(~ambiguous.reshape(v.shape))&(v>.08)&(v<.35)
    return v,{'main':valid&(dist<30),'strict':valid&(dist<20),'permissive':valid&(dist<50)}, {'sourceReportedCoverageWithin60N60S':.86,'distanceMain':30,'distanceStrict':20,'distancePermissive':50,'ambiguousAlternateWidth':.035,'ambiguousExtraRGB':15,'legendCrop':[27,190,37,418],'mapBounds':[59,11,915,297]}

def sol(lat,Ls):
    phi=np.radians(lat);d=np.arcsin(np.sin(np.radians(25.19))*np.sin(np.radians(Ls)))
    a=np.sin(phi)*np.sin(d);b=np.maximum(0,np.cos(phi)*np.cos(d));h=np.arccos(np.clip(-a/np.maximum(b,1e-14),-1,1))
    return np.maximum(0,(a*h+b*np.sin(h))/np.pi)

def agg(v,masks):
    t0,t1,l0,l1=coords();lat=(t0+t1)/2
    a=np.radians(l1-l0)[None,:]*(np.sin(np.radians(t0))-np.sin(np.radians(t1)))[:,None]
    # exact overlap of area to each 5° lat by 30° east lon bin. No gap filling.
    def bweights(lo,hi,w,e):
        latw=np.maximum(0,np.sin(np.radians(np.minimum(t0,hi)))-np.sin(np.radians(np.maximum(t1,lo))))
        lonw=np.zeros(len(l0))
        for k in (0,360,720):lonw+=np.maximum(0,np.minimum(l1,e+k)-np.maximum(l0,w+k))
        return latw[:,None]*np.radians(lonw)[None,:]
    seasonS=np.stack([sol(lat,L) for L in (45,135,225,315)],axis=0)
    # annually insolation-weighted: dt/dLs∝r², normal S∝r⁻² cancel; integrate equal Ls quadrature.
    annualS=np.mean(np.stack([sol(lat,L+.5) for L in range(360)]),axis=0)
    def stat(weights,den,mask):
        w=weights*mask;sw=w.sum();q=v[mask];vv=float(np.sum(w*v)/sw) if sw>0 else None
        sd=float(np.sqrt(np.sum(w*(v-vv)**2)/sw)) if sw>0 else None
        return {'coverage':float(sw/den) if den else None,'mean':vv,'spatialSD':sd}
    bins=[];bands=[]
    for i,lo in enumerate(range(-60,60,5)):
        hi=lo+5
        for west in range(0,360,30):
            W=bweights(lo,hi,west,west+30);den=math.radians(30)*(math.sin(math.radians(hi))-math.sin(math.radians(lo)))
            b={'latMin':lo,'latMax':hi,'lonMinEast':west,'lonMaxEast':west+30,'areaSteradian':den,'stats':{k:stat(W,den,m) for k,m in masks.items()}}
            bins.append(b)
        W=bweights(lo,hi,0,360);den=2*math.pi*(math.sin(math.radians(hi))-math.sin(math.radians(lo)))
        bands.append({'latMin':lo,'latMax':hi,'latCenter':lo+2.5,'areaSteradian':den,'stats':{k:stat(W,den,m) for k,m in masks.items()}})
    # Covered portion of whole sphere, plus reflected energy denominator includes ALL
    # latitudes for coverage; map polygon covers only ±60. Integrate theoretical full
    # sphere: incident cosine averaged over sphere always .25 for instantaneous sun.
    annual={};season=[]
    for k,m in masks.items():annual[k]=stat(a*annualS[:,None],math.pi,m)
    for idx,L in enumerate((45,135,225,315)):season.append({'Ls':L,'stats':{k:stat(a*seasonS[idx,:,None],math.pi,m) for k,m in masks.items()}})
    globe={k:stat(a,4*math.pi,m) for k,m in masks.items()}
    region={k:stat(a,4*math.pi*math.sin(math.radians(60)),m) for k,m in masks.items()}
    return {'bins':bins,'bands':bands,'globalArea':globe,'coveredRegionArea':region,'annualInsolationWeighted':annual,'seasonInsolationWeighted':season}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('pdf',type=Path);parser.add_argument('--download',action='store_true');args=parser.parse_args()
    if args.download:args.pdf.write_bytes(urllib.request.urlopen(URL,timeout=60).read())
    raw=args.pdf.read_bytes();assert sha(raw)==PDF_SHA
    doc=fitz.open(stream=raw,filetype='pdf');result={'schema':'figure-derived-coarse-A45-v1','sourceDOI':'10.1016/j.icarus.2014.10.029','authorPDF':URL,'pdfSHA256':PDF_SHA,'imageSHA256':{str(k):x for k,x in IMAGE_SHA.items()},'bounds':{"lat":'−60..60',"eastLongitude":'0..360'},'warning':'Not the numeric OMEGA archive. Figure-derived coarse estimates only; missing/clipped values unknown; contemporary surface epoch MY26..30. Absolute A45-like hemispheric albedo at tauVis=.7, not TES TOA, polar unknown.', 'maps':{}}
    for name,xref,shape,func in [('fig3Composite',29,(325,946,3),fig3),('fig9PreGDS',58,(926,945,3),fig9)]:
        p=readfig(doc,xref,shape);v,masks,meta=func(p);s=agg(v,masks);result['maps'][name]={'meta':meta,**s}
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
if __name__=='__main__':main()
