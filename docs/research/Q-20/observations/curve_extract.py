"""Original Hudson Fig.4 observed mass/time dots, not regression segments.
Only selected observations are published. Requires local institutional PDF and
PyMuPDF for optional exact regeneration. Test/report needs stdlib only.
"""
import csv, io, sys, pathlib, hashlib,statistics as st
HERE=pathlib.Path(__file__).parent
PDF_SHA='bd39ceebbd18497ff5a1ceee957dc105e99a4902b862313e2ead5dd290cdc1c1'
# Axis corners read from actual vector outline in PDF page 10, coordinates pt.
X0,X1,YTOP,YBOT=182.19900512695312,452.47100830078125,61.53802490234375,117.9010009765625
TARGET=(0,.25,.5,1,2,4,6,8,10,12,14,16,18,20,22)
def data(pdf):
    import fitz
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==PDF_SHA
    with fitz.open(pdf) as doc:dots=doc[9].get_drawings()
    pts=[]
    for d in dots:
        r=d['rect'];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
        if d['type']=='f' and d['fill']==(0.,0.,0.) and len(d['items'])==4 and all(i[0]=='c' for i in d['items']) and abs(r.width-1.21)<.01 and abs(r.height-1.21)<.01 and X0-.001<=x<=X1 and YTOP<=y<=YBOT:
            pts.append((max(0,(x-X0)/(X1-X0)*25*3600), (180.+(YBOT-y)/(YBOT-YTOP)*10.)/1000))
    assert len(pts)==1341 and all(pts[i][0]>pts[i-1][0] for i in range(1,len(pts)))
    subs=[min(pts,key=lambda p:abs(p[0]-h*3600)) for h in TARGET]
    file=io.StringIO();csvs=csv.writer(file,lineterminator='\n');csvs.writerow(['source','curve_id','target_s','t_plotted_s','gross_kg','loss_since_first_kg'])
    for h,(t,m) in zip(TARGET,subs):csvs.writerow(['Hudson2007','fig4-2006-02-17',round(h*3600),round(t),f'{m:.5f}',f'{subs[0][1]-m:.5f}'])
    return file.getvalue()
if __name__=='__main__':
    s=data(pathlib.Path(sys.argv[1]));f=HERE/'hudson-curve.csv'
    if '--check' in sys.argv:assert s==f.read_text()
    else:f.write_text(s)
