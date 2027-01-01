"""Independent explicit RK4 of the squared-bound O2 mass for Q273.
Reads only the canonical ledger and output file; does not import candidate solver."""
import csv,json,pathlib
import numpy as np
p=pathlib.Path(__file__).resolve().parent
r=list(csv.DictReader((p.parent/'Q-262/oxygen-ledger.csv').open()))[:179]
v=json.loads((p/'front-results.json').read_text())
d=np.arange(179); m=np.array([float(i['o2KgM2']) for i in r]); x=np.array([float(i['ppm'])*1e-6 for i in r]); T=np.array([float(i['temp'])+273.15 for i in r])
G=3.71; MW=.0319988; M=np.array([float(i['pressure'])*100/G for i in r])-m
N=(m/MW)*(1/x-1); S=1500*.012672652495030124
f=np.array([i['f'] for i in v['rows']]); D=np.array([i['D'] for i in v['rows']]); z=np.array([i['depthLimit'] for i in v['rows']]); cap=np.minimum(m[0],f*S*z)
def rate(t,B2):
    remaining=np.maximum(0,m[0]-np.sqrt(np.clip(B2,0,cap**2)))
    p=G*(np.interp(t,d,M)+remaining)*remaining/(MW*np.interp(t,d,N)+remaining)
    return 2*f**2*S*D*p*MW/(8.314462618*np.interp(t,d,T))*86400
def solve(step):
    B=np.zeros(len(f))
    for k in range(round(178/step)):
        t=k*step
        a=rate(t,B); b=rate(t+step/2,B+step*a/2); c=rate(t+step/2,B+step*b/2); e=rate(t+step,B+step*c)
        B=np.clip(B+step*(a+2*b+2*c+e)/6,0,cap**2)
    return np.sqrt(B)
a,b=solve(.02),solve(.01); expected=np.array([i['bound'] for i in v['rows']])
err=float(np.max(np.abs(b-expected))); conv=float(np.max(np.abs(a-b)))
assert err<2e-8 and conv<2e-8 and np.all(b<=cap+1e-14)
print(json.dumps({'scenarios':len(f),'maxIndependentVsCandidateKgM2':err,'maxRefinementKgM2':conv},indent=2))
