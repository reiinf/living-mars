"""Independent reading of the published predicted lines, NOT regression on flight data.
Source: Sato et al. 2024, Fig.5 bottom row (panels b/e/h):
https://ars.els-cdn.com/content/image/1-s2.0-S0273117724007695-gr5_lrg.jpg
Download source independently. Do not copy the figure into archive. Pixel coordinates
are measured axes and broad, hand-selected gates around the visibly thick predicted line,
not fits to the article's zero-head coefficients. Approximate digitization only.
"""
from PIL import Image
import numpy as np,sys,json,hashlib,math
raw=open(sys.argv[1],'rb').read();im=np.array(Image.open(sys.argv[1]).convert('L'))
assert im.shape==(2146,3248)
# from the vertical and horizontal axes of each graph
panels=[('b',.2,172,1076,36.71,63.,39.,-.22),('e',.4,1258,2160,56.21,20.5,97.,-1.0),('h',.6,2339,3241,82.19,7.9,109.,-2.45)]
ytop=1436; ybottom=2001;g=3.73; gre=9.81
out=[]
for panel,d,x0,x1,C,L,gate_slope,gate_intercept in panels:
  # The x-axis ticks are 0,.02,.04,.06; right boundary .07. y-axis -1..5 mm/s.
  # Exclude dense circles at low x and outer edge; use interior .045 to .058.
  points=[]
  for x in range(round(x0+(x1-x0)*.045/.07),round(x0+(x1-x0)*.058/.07),2):
    xx=(x-x0)*.07/(x1-x0)
    yc=ytop+(5-(gate_slope*xx+gate_intercept))*(ybottom-ytop)/6
    lo=max(ytop+5,round(yc-13));hi=min(ybottom-5,round(yc+13));
    col=im[lo:hi+1,x-2:x+3].mean(axis=1); ids=np.where(col<120)[0]
    if ids.size==0:continue
    chunks=np.split(ids,np.flatnonzero(np.diff(ids)>1)+1)
    # thick solid prediction is wider/denser than confidence bounds or dashed sample regression
    chunk=max(chunks,key=lambda z:(len(z),-col[z].mean()))
    if len(chunk)<4:continue
    yy=lo+float(np.mean(chunk));v=5-(yy-ytop)*6/(ybottom-ytop);points.append((x,yy,xx,v))
  arr=np.array(points);assert len(arr)>35
  x,y=arr[:,2],arr[:,3];coef=np.polyfit(x,y,1);res=y-np.polyval(coef,x);good=np.abs(res)<.07;coef=np.polyfit(x[good],y[good],1);slope,intercept=map(float,coef)
  A=C/(gre*L);v05=slope*.05+intercept;expected05=C*.05-A*g
  out.append({'panel':panel,'beadDiameterMm':d,'axesX0Px':x0,'axesX07Px':x1,'axesY5Px':ytop,'axesYMinus1Px':ybottom,
   'gateLineApprox':[gate_slope,gate_intercept], 'pointsBeforeRobustFit':len(x),'pointsUsed':int(good.sum()),'predictedLineDigitizedSlopeMm2S':slope,'predictedLineDigitizedInterceptMmS':intercept,
   'rmsPixelVelocityFitMmS':float(np.sqrt(np.mean((y[good]-np.polyval(coef,x[good]))**2))),
   'zeroHeadTable3SlopeMm2S':C,'zeroHeadInterceptMmS':-A*g,'zeroHeadEquilibriumRiseMm':L*gre/g,'figurePredictedVelocityAt1overLpoint05MmS':v05,'zeroHeadVelocityAt1overLpoint05MmS':expected05,
   'differenceAt1overLpoint05MmS':v05-expected05,'equivalentHeadAt1overLpoint05MmIfOtherAssumptionsExact':(v05-expected05)/(A*g*.05),
   'sampledPlotLineCoordinatesPx':[list(map(float,p[:2])) for p in points[::10]]})
print(json.dumps({'sourceSHA256':hashlib.sha256(raw).hexdigest(),'scope':'Thick published *predicted* lines digitized, not measured scatter. The actual flight head history (potentially varying), starting front and replicate raw data are unavailable from table. Inferred equivalent head is NOT measured; large mismatch falsifies treating the figure as a zero-inlet-head experiment. A/B coefficients and 1G λ are ground calibration; no independently calibrated Mars-soil K or adsorption.', 'gMs2':g,'results':out},indent=2))
