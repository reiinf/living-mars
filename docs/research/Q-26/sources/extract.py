#!/usr/bin/env python3
"""Extract Tsai et al. (2018) Table 1 and Fig. 3 vector marker centers. Python3, PyMuPDF and Poppler.
No OCR curve fitting; marker centers = approximate published plotted observations, not underlying raw sensor logs.
"""
import argparse,collections,hashlib,json,re,subprocess
from pathlib import Path
import fitz
SHA='2079c098e5620850b5768a97a252096a69f4f68320349749dad9589b8f823358'
SOILS=('B35','B60','B150','B320')

def table(p):
 txt=subprocess.check_output(['pdftotext','-layout',str(p),'-'],encoding='utf-8');start=txt.index('Table 1: Geometric mean grain size');end=txt.index('Cumulative infiltration (cm)',start);tab=txt[start:end]; rows=[]
 for l in tab.splitlines():
  if l.count('±')!=4:continue
  matches=re.search(r'(?:^\s*|\s+)(10|20|40)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s*$',l)
  if not matches:raise ValueError(l)
  i=len(rows)//3;rows.append([SOILS[i],(451,348,138,13)[i],int(matches.group(1)),*map(float,matches.groups()[1:]),(60,60,60,30)[i]])
 assert len(rows)==12 and rows[0]==['B35',451,10,1.36,.006,.46,.003,.44,.011,19.68,.683,60],rows
 return rows

def fig(p):
 with fitz.open(str(p)) as doc:
  ds=doc[3].get_drawings();out=[];axes=[]
  for i,axis_id in enumerate((14,292,629,965)):
   # fixed vector path number tied to source PDF hash; assert semantic axis box.
   a=ds[axis_id]['items'][0];assert a[0]=='re'; r=a[1];assert 118<r.width<120 and 89<r.height<91
   xmax=(80,250,1000,2500)[i];ymax=(25,25,30,14)[i];axes.append([SOILS[i],*[round(v,5) for v in r],xmax,ymax])
   points=collections.defaultdict(list)
   for idx,d in enumerate(ds):
    rgb=d['color']; b=d['rect'];x=(b.x0+b.x1)/2;y=(b.y0+b.y1)/2
    if not rgb or not r.x0-.15<=x<=r.x1+.15 or not r.y0-.15<=y<=r.y1+.25:continue
    # Red circle = 10 cm; green upward triangle = 20 cm; blue square outline = 40 cm. Match legend, avoid duplicate fill path.
    color=(10 if rgb[0]>.8 and rgb[1]<.2 else 20 if rgb[1]>.45 and rgb[0]<.1 else 40 if rgb[2]>.6 and rgb[0]<.4 else None)
    if color is None or len(d['items'])!={10:12,20:3,40:1}[color] or not 2.2<b.width<3.1 or not 2.2<b.height<2.8:continue
    t=(x-r.x0)/r.width*xmax;F=(r.y1-y)/r.height*ymax
    # Small centre asymmetry at zero is graph discretization; store actual vector observation, not clamped.
    points[color].append([round(t,4),round(F,5)])
   assert set(points)=={10,20,40}
   for head in (10,20,40):
    out.append(dict(soil=SOILS[i],head_cm=head,points=sorted(points[head])))
 return axes,out

def build(pdf):
 digest=hashlib.sha256(pdf.read_bytes()).hexdigest()
 if digest!=SHA:raise ValueError(f'Unexpected PDF version: {digest}; vector path ids must be verified before reuse')
 t=table(pdf);a,f=fig(pdf);return {'source_pdf_sha256':digest,'table1_columns':['soil','d50_times_1e-4cm','head_cm','rho_bulk_g_cm3','rho_sd','porosity','porosity_sd','mobile_delta_theta','delta_theta_sd','Ks_times_1e-2_cm_s','Ks_sd_same_units','column_length_cm'],'table1_rows':t,'fig3_axes_columns':['soil','x_left_pt','y_top_pt','x_right_pt','y_bottom_pt','x_max_s','y_max_cm'],'fig3_axes':a,'fig3_marker_columns':['t_s_approx','F_cm_approx'],'fig3_series':f}

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--pdf',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.write_text(json.dumps(build(a.pdf),indent=2,ensure_ascii=False)+'\n')
