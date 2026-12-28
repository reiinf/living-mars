"""Small frozen Q15 cap summary; exact source hash required."""
import csv,math,hashlib,json,sys
from pathlib import Path
src=Path(sys.argv[1]);sha=hashlib.sha256(src.read_bytes()).hexdigest()
expected='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0'
if sha!=expected:raise ValueError('wrong frozen Q15 source')
A=4*math.pi*3389500**2;rows=list(csv.DictReader(src.open()))
bands=[(i,i+5,A*(math.sin(math.radians(i+5))-math.sin(math.radians(i)))/2) for i in range(-90,90,5)]
def caps(r,side):
 b=[(lo,hi,a,float(r[f'CO2iceKgM2_{lo}_{hi}'])) for lo,hi,a in bands if (lo>=0)==(side=='N')]
 return sum(a*m for lo,hi,a,m in b), b
entries={}
for side,lo,hi in [('N',85,90),('S',-90,-85)]:
 local=max(rows,key=lambda r:float(r[f'CO2iceKgM2_{lo}_{hi}']))
 peak=max(rows,key=lambda r:caps(r,side)[0]);m,b=caps(peak,side)
 entries[side]={'hemispherePeak':{'modelDay':float(peak['model_day']),'Ls':float(peak['midstep_Ls_deg']),'massKg':m,'bands':[{'lo':i,'hi':j,'areaM2':a,'massKgM2':x,'massKg':a*x} for i,j,a,x in b]},'polarBeltPeak':{'modelDay':float(local['model_day']),'Ls':float(local['midstep_Ls_deg']),'massKgM2':float(local[f'CO2iceKgM2_{lo}_{hi}']),'areaM2':next(a for i,j,a in bands if i==lo and j==hi),'groundK':float(local[f'groundK_{lo}_{hi}'])}}
print(json.dumps({'sourceSHA':sha,'rows':len(rows),'planetAreaM2':A,'entries':entries},indent=2))
