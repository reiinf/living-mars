#!/usr/bin/env python3
"""Independent depth-column reduction. Input: locally saved full Mellon 2009 article (HTML).
Extract numeric depths from Tables 1/2 separately from Table 3 (censored); no external dependencies."""
import sys,json,statistics,re,math
from html.parser import HTMLParser
from pathlib import Path
CITE='Mellon et al. (2009), JGR 114 E00E07, doi:10.1029/2009JE003417, Tables 1–3. Statistics are an independent reduction of the reported depth column; sample points/trenches were selected deliberately (not area weighted).'
NOTE='Harmonic mean is only an equal-point, equal-D and equal-boundary illustration of ∝1/L. Sampling is nonrandom, material differences and boundary forcing violate these assumptions in nature; this is not a measured flux or a field-effective diffusion coefficient.'
class Tables(HTMLParser):
 def __init__(self):super().__init__();self.tables=[];self.tab=None;self.row=None;self.cell=None
 def handle_starttag(self,k,attrs):
  if k=='table':self.tab=[]
  if k=='tr' and self.tab is not None:self.row=[]
  if k in ('td','th') and self.row is not None:self.cell=''
 def handle_data(self,t):
  if self.cell is not None:self.cell+=t
 def handle_endtag(self,k):
  if k in ('td','th') and self.cell is not None:self.row.append(' '.join(self.cell.split()));self.cell=None
  if k=='tr' and self.row is not None:self.tab.append(self.row);self.row=None
  if k=='table' and self.tab is not None:self.tables.append(self.tab);self.tab=None
def reduce(tables):
 # Parse only original three trench tables, in publisher order, reject truncation or changed schema.
 groups=[]
 for table in tables:
  if not any(len(r)>=5 and 'trench' in r[0].lower() and 'depth' in r[3].lower() for r in table):continue
  vals=[float(r[3]) for r in table if len(r) in (5,7) and re.fullmatch(r'[A-Z]{1,3}',r[0]) and re.fullmatch(r'\d+(?:\.\d+)?',r[3])]
  groups.append(vals)
 if list(map(len,groups))!=[14,49,28]:raise ValueError('incomplete/changed original table rows: '+str(list(map(len,groups))))
 def stats(v):
  n=len(v);a=sum(sorted(v))/n;h=n/sum(1/d for d in sorted(v))
  return {'n':n,'min':min(v),'max':max(v),'median':statistics.median(v),'mean':a,'harmonic':h,'meanOverHarmonic':a/h}
 return dict(schema='q20-phoenix-geometric-heterogeneity-v1',citation=CITE,lightIce=stats(groups[0]),iceCement=stats(groups[1]),allDetections=stats(groups[0]+groups[1]),
   rightCensoredDepths=dict(n=len(groups[2]),maximumExcavationLowerBoundCm=max(groups[2])),unitsForDepths='cm',capacityNote=NOTE)
if __name__=='__main__':
 t=Tables();t.feed(Path(sys.argv[1]).read_text());Path(sys.argv[2]).write_text(json.dumps(reduce(t.tables),ensure_ascii=False,indent=2)+'\n')
