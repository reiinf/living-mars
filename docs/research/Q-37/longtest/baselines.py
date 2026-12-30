from pathlib import Path
import sys,time,json,argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'Q-35'/'lowdiff'))
from run import *
from dataclasses import replace
def available(q,m,z,p):
 s=q[:,0];sm=np.dot(m.area,s)/sum(m.area)
 return float(np.sum(m.area*(np.sum(q[:,1:]**2,axis=1)/(2*s)+p.cs2*(s*np.log(s/sm)-s+sm))))
def bench(l,scheme,days):
 m=Mesh(l,R); z=np.zeros(m.n)
 q0=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 pp=replace(p,shear_aware=(scheme=='q33shear'))
 solver=run if scheme=='q35' else original_run
 q=q0.copy();E0=available(q0,m,z,p);rows=[]
 t=time.monotonic();cpu=time.process_time();steps=0
 for day in range(1,days+1):
  q,info=solver(q,z,m,pp,SOL);steps+=info['steps']
  if day in {1,3,5,10,20,30,days}:
   row=dict(scheme=scheme,cells=m.n,sols=day,steps=steps,elapsed_s=time.monotonic()-t,cpu_s=time.process_time()-cpu,available_change=available(q,m,z,p)/E0-1,pressure_rms_Pa=norm((q[:,0]-q0[:,0])*p.g,m),**metrics(q0,q,m,z,p))
   rows.append(row); print(json.dumps(row),flush=True)
 return rows
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('level',type=int);ap.add_argument('scheme');ap.add_argument('sols',type=int);args=ap.parse_args()
 bench(args.level,args.scheme,args.sols)
