from pathlib import Path
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
root=Path(__file__).parent
fig,axs=plt.subplots(2,3,figsize=(11,6.8),layout='constrained',facecolor='#161b22')
for row,(name,ru) in enumerate([('valles','Долины Маринера'),('hellas','Эллада')]):
    d=np.load(root/f'{name}-72m.npz')
    z=d['z']; depth=d['depth'];acc=d['contributing']/1e6
    extent=[0,z.shape[1]*72*np.cos(np.deg2rad(d['latitude'].mean()))/1000,0,z.shape[0]*72/1000]
    ax=axs[row,0];ax.imshow(LightSource(azdeg=315,altdeg=45).shade(z,cmap=plt.cm.terrain,vert_exag=1,dx=72*np.cos(np.deg2rad(d['latitude'].mean())),dy=72),extent=extent)
    ax.set_title(ru+' · высота',color='white',fontsize=11)
    ax=axs[row,1];ax.imshow(z,cmap='gray',extent=extent,alpha=.60)
    im=ax.imshow(np.ma.masked_where(depth<5,depth),cmap='Blues',extent=extent,vmin=0,vmax=80)
    cb=fig.colorbar(im,ax=ax,shrink=.78,label='м')
    cb.ax.yaxis.label.set_color('white');cb.ax.tick_params(colors='white',labelsize=8)
    ax.set_title('Впадины ≥ 5 м (не вода)',color='white',fontsize=11)
    ax=axs[row,2];im=ax.imshow(np.log10(np.maximum(acc,0.001)),cmap='magma',extent=extent,vmin=-2,vmax=2)
    cb=fig.colorbar(im,ax=ax,shrink=.78,ticks=[-2,-1,0,1,2])
    cb.ax.set_yticklabels(['0,01','0,1','1','10','100']);cb.ax.set_ylabel('км²',color='white');cb.ax.tick_params(colors='white',labelsize=8)
    ax.set_title('Площадь потенциального стока',color='white',fontsize=11)
    for ax in axs[row]:
        ax.set_aspect('equal');ax.tick_params(colors='#c0c6d0',labelsize=8);ax.set_xlabel('км',color='#c0c6d0',fontsize=8)
        ax.set_ylabel('км',color='#c0c6d0',fontsize=8)
fig.suptitle('Рельеф MESA, сетка 72 м · сухая диагностика, не прогноз рек',color='white',fontsize=15)
fig.savefig(root/'preview.png',dpi=125,facecolor=fig.get_facecolor())
Image.open(root/'preview.png').convert('RGB').save(root/'preview.webp',quality=82,method=6)
