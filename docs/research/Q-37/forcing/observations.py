"""No tuning: compare fixed illustrative dry column against existing MEDA holdout."""
from model import *
from pathlib import Path
import numpy as np
import json
from datetime import datetime,timezone
HERE=Path(__file__).resolve().parent
data=json.loads((HERE.parents[1]/'Q-07/meda/bins.json').read_text())
def approx_ls(date):
    d=(datetime.fromisoformat(date+'T12:00:00+00:00')-datetime(2000,1,1,12,tzinfo=timezone.utc)).total_seconds()/86400
    M=np.deg2rad(19.3871+.52402073*d)%(2*np.pi);ea=M
    for _ in range(8): ea-=(ea-E*np.sin(ea)-M)/(1-E*np.cos(ea))
    nu=2*np.arctan2(np.sqrt(1+E)*np.sin(ea/2),np.sqrt(1-E)*np.cos(ea/2))
    ls=(nu+PERI)%(2*np.pi)
    eot=(2.861*np.sin(2*ls)-.071*np.sin(4*ls)+.002*np.sin(6*ls)-np.rad2deg((nu-M+np.pi)%(2*np.pi)-np.pi))/15.
    return np.rad2deg(ls),eot
f=Forcing();cp=735.;g=3.71;p=636.;mass=p/g
lat=np.deg2rad(18.44);xyz=np.array([[np.cos(lat),0,np.sin(lat)]])
out={}
for sol,date in [(34,'2021-03-25'),(35,'2021-03-26')]:
    ls,eot=approx_ls(date);lsstart=sun(-12*SOL,ls)[2];longitude0=180-15*eot
    q=np.array([[mass,0.,0.,0.,mass*cp*210.]])
    S=np.array([f.surface_capacity*210.])
    q,S,_=source(q,S,xyz,cp,0,12*SOL,f,lsstart,longitude0)
    hours=np.linspace(0,24,289)
    ts=[float(S[0]/f.surface_capacity)];ta=[float(q[0,4]/(mass*cp))]
    for a,b in zip(hours[:-1],hours[1:]):
        q,S,_=source(q,S,xyz,cp,12*SOL+a*SOL/24,(b-a)*SOL/24,f,lsstart,longitude0)
        ts.append(float(S[0]/f.surface_capacity));ta.append(float(q[0,4]/(mass*cp)))
    result={'approx_ls_deg':ls,'approx_eot_hours':eot}
    for key,pred in [('groundK',ts),('airK',ta),('pPa',np.full(len(hours),p))]:
        rows=np.array([x for x in data['sols'][str(sol)][key] if x is not None])
        x,y=rows[:,0],rows[:,1];estimate=np.interp(x,hours,pred)
        result[key]={'n':len(x),'observed_range':[float(y.min()),float(y.max())],
            'model_range_at_observed_times':[float(estimate.min()),float(estimate.max())],
            'rmse':float(np.sqrt(np.mean((estimate-y)**2))),'bias':float(np.mean(estimate-y))}
    out[str(sol)]=result
(HERE/'observations-results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
