from pathlib import Path
import numpy as np,json
P=Path(__file__).resolve().parent
b=np.load(P/'broad-summary.npz');c=np.load(P/'clear-summary.npz');r=np.load(P/'clearresume-summary.npz');a=c['stats'];z=r['stats'].copy()
for k in ('q','s','I','N','U','Ng'):assert np.array_equal(c[k],r[k+'0'])
cum=[13,14,16,17,18,19];z[:,cum]+=a[-1,cum];clear=np.vstack((a,z));assert len(clear)==54 and clear[-1,0]-14400==10800
S={'broad':b['stats'],'clearJoined':clear}
for k in ('tailclear','tailbroad'):
 if (P/(k+'-summary.npz')).exists():S[k]=np.load(P/(k+'-summary.npz'))['stats']
out={k:dict(stages=len(s),accepted=float(s[-1,0]),final=s[-1].tolist(),maxInternalResidual=s[:,8:13].max(axis=0).tolist())for k,s in S.items()}
for a,b in [('broad','clearJoined'),('tailbroad','tailclear')]:
 if a not in S:continue
 s,c=S[a],S[b];v=s[-1];w=c[np.flatnonzero(c[:,0]==v[0])[0]];out[a]['matchedClear']=dict(time=float(v[0]),airIceKg=[float(v[2]+v[3]),float(w[2]+w[3])],settledKg=[float(v[14]),float(w[14])],relativeAirIce=float((v[2]+v[3])/(w[2]+w[3])-1),relativeSettled=float(v[14]/w[14]-1))
(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
