#!/usr/bin/env python3
"""Numeric EPF sample medians of observed '+' neighbourhoods (model curves sometimes nearby).
Input: pdftoppm -f 4 -l 4 -r 150 -png -singlefile Clancy_aerosol_studies_JGR_2003.pdf fig4
python3 digitize-epf.py fig4.png
No source figure is redistributed. Calibrated graph coordinates and windows explicit.
"""
import hashlib,sys,json
import numpy as np
from PIL import Image
p=sys.argv[1]
assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='4467a34b3993df1632659eefbd6035fed9a656cb4dbf9c9e7fa568aec015eb03'
im=np.array(Image.open(p).convert('L'))
fig2=[(-77,181,371,9),(-52,248,424,7),(0,390,449,7),(52,532,396,8),(76,596,258,10)]
fig3=[(e,round(913+2.71*e),y,7) for e,y in zip([-72,-60,-48,-36,-24,-12,0,12,24,36,48,60,72],[938,966,1010,1036,1068,1098,1108,1101,1086,1072,1038,993,930])]
# Note figure 3 center windows from visual location; plus cluster and overlaid model can coincide.
def sample(records,f):
 rows=[]
 for e,x,y,u in records:
  h=20 if f==2 else 29
  v=im[y-h:y+h+1,x-u:x+u+1]
  yy,xx=np.where(v<100)
  assert len(yy)>20
  m=float(np.median(yy)+y-h)
  I=(.08+(476-m)*.14/307) if f==2 else (.1+(1133-m)*.1/308)
  rows.append(dict(emission=e,ifMeasured=round(I,5),pixelMedianY=m,count=len(yy)))
 return rows
# Estimate constant along-track relative azimuth only from the plotted phase-angle labels.
# These are coarse 5deg annotations, not original spacecraft geometry. At e=0 obey phase=i exactly.
def azimuth(i,angles):
 v=np.array(angles)*np.pi/180;e,p=v[:,0],v[:,1];i*=np.pi/180
 x=np.sin(i)*np.sin(e);b=np.cos(p)-np.cos(i)*np.cos(e)
 c=np.dot(x,b)/np.dot(x,x);return float(np.rad2deg(np.arccos(c)))
f2angles=[(-72,55),(-50,45),(55,85),(75,100)]
f3angles=[(-75,75),(-54,60),(-28,45),(31,50),(53,65),(75,85)]
data={
 'primary':'Clancy et al. 2003 JGR 10.1029/2003JE002058 Figures 2/3, https://www.mars.asu.edu/christensen/docs/Clancy_aerosol_studies_JGR_2003.pdf, physical page4',
 'pdfSHA256':'9bd42817734ce14e3846edbe336514c89210a471b8f798d5901023d2c6acb338','pngSHA256':'4467a34b3993df1632659eefbd6035fed9a656cb4dbf9c9e7fa568aec015eb03',
 'units':'Solar band reflectance NOT scaled for nonzero incidence angle; use raw pi I/Fnormal. Band 0.3–3 micron, effective ≈0.7 micron. One-dimensional audit, published approximate geometry.',
 'readout':'approx ±0.003–0.007 I/F Fig2 and ±0.005–0.012 Fig3, coarse phase labels ±5°; model lines can enter median; not raw sensor precision.',
 'scenes':[dict(id='OCK4088',role='development',Ls=210.4,lat=14.8,westLon=297,incidence=47,phaseLabels=f2angles,relativeAzimuth=azimuth(47,f2angles),observations=sample(fig2,2),published={'Pathfinder':[.45,.11,.92],'IRTM':[.40,.10,.94],'bright':[.40,.09,.95]}),
 dict(id='OCK4242',role='holdout',Ls=218.1,lat=-12,westLon=22,incidence=38,phaseLabels=f3angles,relativeAzimuth=azimuth(38,f3angles),observations=sample(fig3,3),published={'Pathfinder':[.80,.10,.92],'IRTM':[.65,.09,.94],'bright':[.75,.06,.95]})],
 'externalIdentifiability':{'Fig22':'2001 dust storm, tau fixed using coincident TES thermal infrared not inferred solely from I/F; authors report below surface normal reflectance fitted by different SSA values (not true hemispheric Lambert A). Figure lacks full incidence/phase geometry, not independent forward scoring.','OCK12062':{'tauVis':1.2,'ssa':[.9,.92,.94],'surfaceNormal':[.14,.12,.10]},'OCK12021':{'tauVis':1.8,'ssa':[.9,.92,.94],'surfaceNormal':[.39,.32,.26]}}
}
print(json.dumps(data,indent=2))

