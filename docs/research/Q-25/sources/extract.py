#!/usr/bin/env python3
"""Extract original observations in selected freeze/chemistry tables via Poppler; no world reads/writes."""
import argparse,json,re,subprocess
from pathlib import Path

def pages(p):return subprocess.check_output(['pdftotext','-layout',str(p),'-'],encoding='utf-8').replace('−','-').replace('–','-')
def section(txt,a,b):return txt[txt.index(a):txt.index(b,txt.index(a)+len(a))]
def val(v):
 if v in ('-','NA',''):return None
 return float(v)

def nomura(txt):
 t1=section(txt,'Table 1.           Experimental','a Seawater temperatures')
 r={}
 for l in t1.splitlines():
  m=re.match(r'^Exp\.\s*(\w+(?:-\w)?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+) to (-?\d+\.\d+)\s+(.*?)\s{2,}(\d+)\s+(\d+(?:\.\d+)?)\s*$',l)
  if m:
   i,Tr,Th,Tw1,Tw2,rest,thick,dS=m.groups();details=rest.split()
   if i=='3-E':iceT1=iceT2=rate=se=r2=None
   else:
    assert len(details)==7,(i,details);iceT1=val(details[0]);iceT2=val(details[2]);rate=val(details[3]);se=val(details[5]);r2=val(details[6].strip('()'))
   r[i]=[float(Tr),float(Th),float(Tw1),float(Tw2),iceT1,iceT2,rate,se,r2,float(thick),float(dS)]
 assert len(r)==9,r
 t2=section(txt,'Table 2. CO 2 concentration','a CO concentration in dry air');a={}
 for line in t2.splitlines():
  if not re.search(r'Exp\s+\d',line):continue
  m=re.search(r'Exp\s+(\d(?:-\w)?)\s+(\d+\.\d+)\s+(?:b )?(\d+\.\d+)\s+(\d+\.\d+)\s+(-|\d+\.\d+)\s+(\d+(?:\.\d+)?)\s*$',line)
  if m:a[m.group(1)]=[val(x) for x in m.groups()[1:]]
 assert set(a)==set(r),a
 return [[key]+r[key]+a[key] for key in r]

def geilfus(txt):
 # fixed layout fields, preserving nulls and negative inferred amounts.
 t=section(txt,'Table 2. Masses of TCO2','water (Figs. 2, 8a)')
 out=[]
 for l in t.splitlines():
  if not re.match(r'^\s+(t =0|\d{2}(\.\d+)?)\s+[0-9]{3,4}(?:\.\d+)?\s+',l):continue
  # numeric values printed near the right edge of their corresponding table column
  m=re.match(r'^\s+(t =0|\d{2}(?:\.\d+)?)\s+(\d+(?:\.\d+)?)',l)
  i=m.group(1); vals=re.split(r'\s{2,}',l.strip()); assert len(vals)==7 or i=='25.5',(i,vals)
  if i=='25.5':vals=['25.5','1029','-','-','-','11.51','0.02'] # original blank in study's inferred ikaite column
  out.append([0 if i=='t =0' else float(i)]+[val(v) for v in vals[1:]])
 assert len(out)==29 and out[-1]==[29.38,987.3,15.82,-.56,.55,26.72,-.15],out
 t1=section(txt,'Table 1. Seawater conditions','(a)');w=[]
 for l in t1.splitlines():
  m=re.search(r'(\d+) January\s+(-?\d+\.\d+\s+\d+\.\d+\s+\d+\s+\d+\s+\d+\s+\d+)\s*$',l)
  if m:w.append([int(m.group(1))]+list(map(float,m.group(2).split())))
 assert len(w)==3,w
 return w,out

def hu(txt):
 t=section(txt,'Pumping time until the solution reaching ikaite solubility','\n\n\n');grp=None;out=[]
 for l in t.splitlines():
  cs=re.split(r'\s{2,}',l.strip())
  if len(cs)<5:continue
  if re.match(r'(pH effect|S \(AWI\) effect|S \(NaCl\) effect|T effect|PO4 concentration effect)',cs[0]):
   grp=['pH','salinity_ASW','salinity_NaCl','temperature','phosphate'][len(out)//4];cs=cs[1:]
  if len(cs)>5 and grp=='phosphate' and cs[0].startswith('S (ASW)'):cs=cs[1:]
  if not grp or len(cs)!=5 or not re.fullmatch(r'-?\d+(\.\d+)?(?: °C| μM)?',cs[0]):continue
  def plusminus(s):return [None,None] if s=='NA' else [float(x) for x in s.split(' ± ')]
  p,ts,tau,logiap,omega=cs;out.append([grp,val(p.split()[0]),val(ts)]+plusminus(tau)+plusminus(logiap)+[val(omega)])
 assert len(out)==20,out
 return out

def main(path):
 n=nomura(pages(path/'nomura2006.pdf'));w,g=geilfus(pages(path/'geilfus2016.pdf'));h=hu(pages(path/'hu2014.pdf'))
 return {'nomura_columns':['id','room_C','headspace_C','water_min_max_initial_final_C_1','water_min_max_initial_final_C_2','ice_15mm_C','ice_30mm_C','growth_mm_hr','growth_SE','growth_fit_r2','last_ice_mm','delta_salinity','headspace_dry_CO2_ppm_initial','delta_ppm','elapsed_h','DIC_initial_umol_kg_solution','salinity_initial'], 'nomura_rows':n,'geilfus_water_columns':['January_day','temperature_C','salinity','TA_umol_kg','nTA_umol_kg','TCO2_umol_kg','nTCO2_umol_kg'],'geilfus_water_rows':w,'geilfus_budget_columns':['DOY_zero_for_t0','TCO2_water_mol_est','TCO2_ice_mol_est','ikaite_ice_from_TA_mol_est','ikaite_ice_from_crystals_mol_est','ikaite_water_mol_est','air_ice_CO2_mol_est_per_interval'],'geilfus_budget_rows':g,'hu_precipitation_columns':['varying_parameter','value','saturation_first_min_model','onset_min_observed','onset_SD','log_IAP_model','log_IAP_SD','Omega_at_onset_model'],'hu_precipitation_rows':h}

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.write_text(json.dumps(main(a.inputs),indent=2,ensure_ascii=False)+'\n')
