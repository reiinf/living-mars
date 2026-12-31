"""Only full Q105 3-year result may be compared with full matching Q93 no-eddy;
never compare partial cap peaks as annual data."""
import importlib.util
from pathlib import Path
import numpy as np,json,hashlib
import model as m
P=Path(__file__).parent
q=json.loads((P/'results.json').read_text())['runs'][0]
assert q['status']=='pass' and q['years']==3 and q['stepsPerYear']==1374
old=json.loads((P.parent/'Q-93/results.json').read_text())['runs'][0]
for k in ('n','stepsPerYear','years','lowerReferenceMassFraction','bulkVerticalHours','mixVerticalHours','northMixHours','kbulk','ktracer','phase','convection'):assert q[k]==old[k],k
D=P.parent/'Q-93';man=json.loads((D/'adjusted-series-manifest.json').read_text());data=[]
for c in man['chunks']:
 p=D/c['name'];assert hashlib.sha256(p.read_bytes()).hexdigest()==c['sha'];data.append(np.load(p)['columns'])
Y=np.concatenate(data)
spec=importlib.util.spec_from_file_location('pack',P/'pack-series.py');pack=importlib.util.module_from_spec(spec);spec.loader.exec_module(pack)
d=pack.verify();assert json.loads((P/'season-series-manifest.json').read_text())['mode']=='complete'
Z=d['columns'];assert np.array_equal(Z[:,0],Y[:,0]);n=18;F=m.q70.forcing(n,1374);W=np.array([v['w'] for v in F['grid']])
names=['lowerCO2','lowerNC','upperCO2','upperNC','frost','groundT','lowerT','upperT','surfaceP','surfaceCO2P','interfaceCO2P','lowerEF','upperEF','columnEF','depression','height','deficitL','deficitU']
fields={}
for j,k in enumerate(names):
 a=Y[:,1+n*j:1+n*(j+1)];b=Z[:,1+n*j:1+n*(j+1)];fields[k]=dict(meanOld=float((a@W).mean()),meanNew=float((b@W).mean()),RMSDifference=float(np.sqrt(((b-a)**2@W).mean())),maxDifference=float(np.max(abs(b-a))))
out=dict(previous='Q93 no eddy, year3',new='Q105 no eddy, year3',alignedLs=bool(np.array_equal(Y[:,0],Z[:,0])),fields=fields,oldCapPeaks=old['capPeaks'],newCapPeaks=q['capPeaks'],oldPressure=old['globalPressureRangePa'],newPressure=q['globalPressureRangePa'],oldOLR=old['OLRannualWm2'],newOLR=q['OLRannualWm2'],oldPressureScores=old['pressureScores'],newPressureScores=q['pressureScores'],oldSurfaceAndColumn=old['surfaceAndColumn'],newSurfaceAndColumn=q['surfaceAndColumn'],oldNegativeFullPhaseEvents=old['convectiveStats']['phaseSNegative'],newNegativeFullPhaseEvents=q['convectiveStats']['phaseSNegative'])
(P/'compare-season.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
