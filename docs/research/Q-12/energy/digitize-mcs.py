#!/usr/bin/env python3
"""Read only known published two MCS figure rasters extracted by pdfimages.
Run: pdfimages -f 4 -l 5 -png McCleeseEtAl10.pdf fig
python3 digitize-mcs.py fig-000.png fig-001.png
Intervals: 5 K contours, exclude blank/black/outside-colour points; nearest actual palette bin.
"""
import sys,hashlib,json
import numpy as np
from PIL import Image
digests=['ea974c4a16a65439055013f99a88f029abf8fbf4c1b1f343c4fb262868d073ea','e3ee9ca7becf631f3972c4ce9af3f016c965f5c3bcab2a79ed547d14a6747957']
geoms=[([116,565,1014,1462],[454,903,1350,1799],[70,591],[446,970],1903,70,1025),([122,571,1018,1466],[460,908,1355,1804],[76,597],[452,975],1907,76,1030)]
def get(path,idx):
    # Poppler output PNG bytes pinned to the original extraction version.
    assert hashlib.sha256(open(path,'rb').read()).hexdigest()==digests[idx]
    im=np.array(Image.open(path).convert('RGB')).astype(float)
    L,R,top,bot,px,y250,y100=geoms[idx]
    vals=np.arange(102.5,250,5);palette=np.array([np.median(im[round(y250+(250-v)*(y100-y250)/150)-2:round(y250+(250-v)*(y100-y250)/150)+3,px-2:px+3,:].reshape(-1,3),0) for v in vals])
    rows={}
    for j in [1,3,5,7]: # seasonal centers, not just equinox/solstice; Ls bin 5° in source
      k=j%4;z=j//4
      for lat in [-60,-45,-30,30,45,60]:
        for p in [60,100,180,300,450]:
          x=round(L[k]+(lat+90)*(R[k]-L[k])/180)
          y=round(top[z]+(np.log10(p)+2)*(bot[z]-top[z])/5)
          area=im[y-2:y+3,x-2:x+3,:].reshape(-1,3);rgb=np.median(area,0)
          dist=np.sqrt(np.sum((palette-rgb)**2,axis=1));m=np.argmin(dist)
          rows[(j*45,lat,p)]=None if dist[m]>55 or np.min(rgb)>230 or np.max(rgb)<70 else float(vals[m])
    return rows
a,b=[get(path,i) for i,path in enumerate(sys.argv[1:3])]
rows=[dict(ls=k[0],lat=k[1],pPa=k[2],night=a[k],day=b[k],mean2LT=(a[k]+b[k])/2) for k in a if a[k]!=None and b[k]!=None]
print(json.dumps(rows,indent=2))
