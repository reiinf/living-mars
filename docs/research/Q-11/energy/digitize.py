#!/usr/bin/env python3
"""Independent recipe for PNAS Fig. 1 numerical checks.
Run: curl -fsSL https://ps.phys.uh.edu/Publications/Creecy_PNAS_2022.pdf -o figure.pdf
     pdfimages -f 4 -l 4 -png figure.pdf graph
     python3 digitize.py graph-000.png (Pillow + NumPy)
No raster supplied. Median of detected coloured line + horizontal uncertainty bars near y.
"""
import sys,hashlib
import numpy as np
from PIL import Image
p=sys.argv[1]
assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='41306fbfc3e9a95d248bfa996b7c43cd7df9d7a4fb15b525b4e17d8341566ef4'
im=np.array(Image.open(p).convert('RGB')).astype(int)
assert im.shape==(590,681,3)
for lat in range(-75,76,15):
    y=round(65+(90-lat)*(512-65)/180)
    v=im[y-2:y+3,80:640];r,g,b=v[:,:,0],v[:,:,1],v[:,:,2]
    values=[]
    for mask in [(r>140)&(g<120)&(b<120),(r>140)&(b>140)&(g<120),(g>140)&(r<120)&(b<120),(b>140)&(r<120)&(g<120),(r<95)&(g<95)&(b<95)]:
        x=np.where(mask)[1]+80
        if lat>=30:x=x[x<478] # legend excluded
        values.append(round(float(20+(np.median(x)-90)/3.035),1))
    print(lat,values)
