"""Audit fresh-process RSS evidence separately from timing and raw array checks."""
from pathlib import Path
import json
P=Path(__file__).resolve().parent
R=json.loads((P/'results.json').read_text());M=json.loads((P/'resident-memory.json').read_text());B=next(iter(R['case'].values()));n=0
def ck(v,k):
 global n
 assert v,k;n+=1
for k,a in M.items():
 ck(a['mode']==k,'method identity');ck(a['fieldSHA']==B['fieldSHA'],'resident run same full actual field bytes');ck(0<a['beforeKiB']<=a['afterKiB'],'fresh process maxRSS');ck(a['stageCPU']>0,'fresh measurement');ck(a['maxSpectralNodes']==M['base']['maxSpectralNodes'] and a['maxMieN']==M['base']['maxMieN'] and a['maxMieK']==M['base']['maxMieK'],'same native dimensions');ck(a['nativeReuseMinimumDBytes']==16*(a['maxMieK']+1),'native expected D storage')
 ck(a['nativeOriginalMaxArrayBytes']>=a['nativeReuseMinimumDBytes'],'native expected original includes A/B storage')
 ck(R['benchmark']['stageMemory'][k]['peak']>=R['benchmark']['stageMemory'][k]['current']>=0,'trace memory records')
p=P/'verification.json';v=json.loads(p.read_text());v['residentMemoryChecks']=n;v['residentScope']='whole fresh process Linux maxRSS; native array dimensional estimate not measured allocation';p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');print(n,'memory checks passed')
