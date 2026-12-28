"""Independent optional positional cross-check of the source PDF, no author-fitted D."""
from pathlib import Path
import csv, hashlib, subprocess, xml.etree.ElementTree as ET, sys, json, re
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
EXPECTED="bd39ceebbd18497ff5a1ceee957dc105e99a4902b862313e2ead5dd290cdc1c1"
KEYS=("thickness_m","P_Pa","Tice_K","Tair_K","RH_pct","J_kg_m2_s","mean_c","delta_rho_kg_m3")
SCALE=[D(".01"),1,1,1,1,D("1e-6"),1,D("1e-3")]
def check(pdf, table):
    pdf=Path(pdf)
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=EXPECTED:raise ValueError("Source version mismatch")
    # Use the PDF word bounding rectangles: no line-matching or table parser shared with extraction.
    xmltext=subprocess.check_output(["pdftotext","-bbox",str(pdf),"-"])
    # The PDF's embedded obsolete symbol bytes produce forbidden controls in Poppler XHTML.
    xmltext=re.sub(rb'[\x00-\x08\x0b\x0c\x0e-\x1f]',b'',xmltext)
    doc=ET.fromstring(xmltext); pages=doc.findall('.//{*}page')
    by_page=[(2,12,95,513,[168,202,235,268,302,346,388,429]),(3,14,88,174,[115,156,193,232,270,324,376,422]),(4,16,95,469,[174,206,238,270,303,345,386,425])]
    expected=list(csv.DictReader(Path(table).read_text().splitlines()))
    reports=[]
    for tid, pg, ymin,ymax, centers in by_page:
        ws=[]
        for w in pages[pg-1].findall('.//{*}word'):
            x=(float(w.attrib['xMin'])+float(w.attrib['xMax']))/2
            y=float(w.attrib['yMin'])
            if ymin-3<=y<=ymax+3 and re.fullmatch(r'\d+(?:\.\d+)?',w.text or ''):
                ws.append((x,y,D(w.text)))
        out=[]
        for x,y,_ in sorted(ws,key=lambda w:w[1]):
            if abs(x-centers[0])>3:continue
            vs=[]
            for xc in centers:
                pts=[w for w in ws if abs(w[0]-xc)<3.5 and abs(w[1]-y)<.7]
                if len(pts)!=1:break
                vs.append(pts[0][2])
            if len(vs)==8:out.append(vs)
        rows=[r for r in expected if int(r['table'])==tid]
        if len(out)!=len(rows): raise AssertionError((pg,len(out),len(rows)))
        for r,v in zip(rows,out):
            for key,scale,vv in zip(KEYS,SCALE,v):
                if D(r[key])!=vv*scale:raise AssertionError((r['run_id'],key,vv*scale,r[key]))
        reports.append({'table':tid,'page':pg,'runs':len(out),'numeric_fields_verified':len(out)*len(KEYS)})
    return {'source_sha256':EXPECTED,'poppler_mode':'bbox: independently compared numeric word positions','fields':KEYS,'results':reports}
if __name__=='__main__':
    print(json.dumps(check(*sys.argv[1:]),indent=2))
