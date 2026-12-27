#!/usr/bin/env python3
"""Summarize observation provenance/qualifiers without touching physics or target times."""
import json,sys
from pathlib import Path
H=Path(__file__).resolve().parent

def run():
 src=json.loads((H/'sources.json').read_text()); bins=json.loads((H/'bins.json').read_text()); chart=json.loads((H/'published-envelope.json').read_text()); out={'sols':{},'paperPdfSha256':chart['sha256'],'pdsProducts':len(src),'pdsTotalRows':sum(s['records'] for s in src)}
 for ss,ch in bins['sols'].items():
  sol=int(ss); ps=[s for s in src if s['sol']==sol];cal=next((x for x in ps if x['product']=='CAL_TIRS'),None);der=next(x for x in ps if x['product']=='DER_TIRS'); e=chart['sols'][ss]; vals=[v for v in e['radW'] if v];
  out['sols'][ss]={'strictIR5clearWheel':None if cal is None else cal['counts'].get('strictTarget',0),'provisionalIR5targetBins':None if cal is None else sum(1 for v in ch['groundK'] if v),'IR5targetRecordsUsed':None if cal is None else sum(v[2] for v in ch['groundK'] if v),'wheelFlag':der['flags']['WHEEL_OUTSIDE_TIRS_DOWNWARD_LOOKING_FOV'],'mastFlag':der['flags']['RSM_HEAD_OUTSIDE_TIRS_UPWARD_LOOKING_FOV'],'sunFlag':der['flags']['SUN_OUTSIDE_TIRS_FOV'],'sunMaskedIR1bins':sum(1 for v in ch.get('skyReportedW',[]) if v),'strictIR1mastBins':sum(1 for v in ch.get('skyStrictW',[]) if v),'fig10bins':len(vals),'fig10minW':min(v[2] for v in vals),'fig10maxW':max(v[3] for v in vals),'fig8c':e['figure8Extrema']}
 (H/'quality.json').write_text(json.dumps(out,indent=2)+'\n');print(out['pdsProducts'],out['pdsTotalRows'])
if __name__=='__main__':run()
