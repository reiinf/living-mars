"""Independent actual last accepted boundary and rejected frost-supported caloric bound."""
import json,re,numpy as np,model as m,hashlib
from pathlib import Path
r=json.loads(Path('failure-state.json').read_text());j=15;U=np.array(r['U']);A=np.array(r['A']);M=np.array(r['frost']);C=np.array(r['C']);g=r['gamma'];T=np.array(r['T']);S,Tair,Ps,Pi,Pc,*_=m.vars(A,g)
U200=C[j]*(200-m.TR)+M[j]*m.q70.hs(200)
assert 0<U200-U[j]<.2 and M[j]>0
# Trial frost differs slightly from accepted frost: use actual rejected trial frost and U in diagnostic.
s=r['reason'];trialU=float(re.search(r'U=([-0-9.]+), frost=',s).group(1));trialM=float(re.search(r'frost=([-0-9.]+), C=',s).group(1));trialC=float(re.search(r'C=([-0-9.]+), Treturned=',s).group(1))
trialBound=trialC*(200-m.TR)+trialM*m.q70.hs(200)
assert trialU>trialBound
out=dict(lat=r['lat'][j],lastTg=float(T[j]),Ta=float(Tair[j,0]),frost=float(M[j]),Pc=float(Pc[j]),Psat200=float(np.exp(m.q70.log_sat(200))),lastRoomJm2=float(U200-U[j]),rejectedTrialOverJm2=float(trialU-trialBound),sourceSHA=hashlib.sha256(Path('failure-state.json').read_bytes()).hexdigest())
Path('root-failure-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
