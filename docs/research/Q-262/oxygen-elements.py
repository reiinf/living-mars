"""Differentiate O2 molecules from oxygen atoms in escaped CO2/CO parents."""
import json,math
from pathlib import Path
from decimal import Decimal as D,getcontext
getcontext().prec=60
P=Path(__file__).resolve().parent
r=json.loads((P/'result.json').read_text(),parse_float=D);v=json.loads((P/'verification.json').read_text(),parse_float=D)
rows=[]
for f in r['canonicalFiles']:
 a=json.loads((P/f['file']).read_text(),parse_float=D);rows.extend(dict(zip(a['columns'],x))for x in a['rows'])
R=D('3389500');G=D('3.71');PI=D('3.1415926535897932384626433832795028841971693993751');area=4*PI*R**2;mass=100*area/G;NA=D('6.02214076e23')
mO=D('15.9994')
def oxygen_eq(co2,co):return co2*2*mO/D('44.0095')+co*mO/D('28.0101')
snaps={}
for day in [0,1,177,178,306,365,1000]:
 z=rows[day];q=oxygen_eq(D(z['escaped_co2']),D(z['escaped_co']));qe=oxygen_eq(D(z['flow_escaped_co2']),D(z['flow_escaped_co']))
 bound=D(z['bound_o2']);snaps[day]=dict(day=day,escapedDirectO2Kg=float(D(z['escaped_o2'])*mass),escapedOxygenAtomsFromCO2COKg=float(q*mass),escapedOxygenAtomsFromCO2CO_count=float(q*mass/(mO/1000)*NA),escapedOxygenAtomsTodayKg=float(qe*mass),escapedAllSpeciesKg=float(sum(D(z['escaped_'+k])for k in ('co2','n2','ar','o2','co','other'))*mass),escapedAllSpeciesTodayKg=float(D(z['grossEscapeEq'])*mass),boundOxygenMaterialKg=float(bound*mass),boundToEscapedOxygenMassRatio=float(bound/q)if q else None,dayEscapeKgS=float(D(z['grossEscapeEq'])*mass/86400),dayBoundOxygenKgS=float(D(z['flow_bound_o2'])*mass/86400))
for z in rows:assert D(z['flow_escaped_o2'])==0 and D(z['escaped_o2'])==0
result={'status':'PASS molecular/elemental distinction; tracked partial escape channels only','snapshots':snaps,'note':'Escaping CO2 and CO contain O atoms; these parent reservoirs are debited, not molecular atmospheric O2. Atomic O and other escape/photochemical routes unresolved, not asserted physically zero.'}
(P/'oxygen-elements.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(snaps[178])
