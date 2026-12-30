"""Actual MESA geometry diagnostic. Not water or a simulation map."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from PIL import Image
from io import BytesIO
HERE=Path(__file__).parent
fig,axes=plt.subplots(2,2,figsize=(10,8.5),dpi=140,facecolor='#f4f3ef')
def trace(r):
 h,w=r.shape;flat=r.ravel();j=(h//2)*w+w//2;xy=[]
 while j>=0:
  xy.append((j%w,j//w));j=int(flat[j])
 return np.asarray(xy)
for i,name in enumerate(('valles','hellas')):
 with np.load('/tmp/q46-mesa/'+name+'-mesa-512.npz') as d:
  z=d['z'];a=d['depth'];route=trace(d['raw']);filled=trace(d['d8'])
  ax=axes[i,0];ax.imshow(z,cmap='copper',interpolation='nearest')
  ax.plot(filled[:,0],filled[:,1],color='#66e2ff',lw=1.5,alpha=.95)
  ax.plot(route[:,0],route[:,1],color='#e6fe4d',lw=1.7)
  ax.scatter([route[-1,0]],[route[-1,1]],s=18,c='#e6fe4d',edgecolors='#111',linewidths=.5)
  ax.scatter([256],[256],s=13,c='white',edgecolors='#111',linewidths=.6)
  ax.add_patch(Rectangle((127.5,127.5),256,256,fill=False,color='white',linestyle='--',linewidth=.8))
  ax.set_title(f'{name.title()} · modelled relief + routes',fontsize=12)
  ax=axes[i,1];im=ax.imshow(np.log1p(a),cmap='viridis',interpolation='nearest')
  ax.add_patch(Rectangle((127.5,127.5),256,256,fill=False,color='white',linestyle='--',linewidth=.8))
  ax.set_title(f'{name.title()} · fill-to-crop depth (log scale)',fontsize=12)
  c=fig.colorbar(im,ax=ax,shrink=.83,ticks=np.log1p([0,1,5,20,100] if name=='valles' else [0,.5,1,2,5,9]));c.ax.set_yticklabels([0,1,5,20,100] if name=='valles' else [0,.5,1,2,5,9]);c.set_label('m',fontsize=9)
  for ax in axes[i]:ax.set_xticks([]);ax.set_yticks([])
fig.suptitle('MESA v1 / 72 m projected grid · geometric tests, NOT water',fontsize=14,fontweight='bold',y=.99)
fig.legend(handles=[Line2D([0],[0],color='#bdcf05',lw=3,label='Unfilled downhill path (stops at local sink)'),Line2D([0],[0],color='#2a98bc',lw=3,label='Filled terrain path (storage assumed, crop edge only)'),Line2D([0],[0],color='gray',linestyle='--',label='Previous Q27 window')],loc='lower center',ncol=1,fontsize=9,frameon=False,bbox_to_anchor=(.5,.005))
fig.subplots_adjust(top=.94,bottom=.12,wspace=.04,hspace=.16)
b=BytesIO();fig.savefig(b,format='png',facecolor=fig.get_facecolor());b.seek(0)
Image.open(b).convert('RGB').save(HERE/'preview.webp',quality=80,method=6)
