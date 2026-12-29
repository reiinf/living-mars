#!/usr/bin/env python3
"""Read factual observations from original data tables; no dependencies except Poppler for Bailey PDF.
Usage: python extract.py --inputs /directory/of/acquired/files --output /directory/dataset.json
All source publications persist at their cited URLs, not in this research packet.
"""
import argparse, csv, io, json, pathlib, re, subprocess
from html import unescape


def cells(content):
    for tr in re.findall(r'<tr\b[^>]*>(.*?)</tr>',content,re.I|re.S):
        yield [unescape(re.sub('<[^>]+>','',s)).strip() for s in re.findall(r'<td\b[^>]*>(.*?)</td>',tr,re.I|re.S)]


def warm_table(content):
    out=[]
    for row in cells(content):
        if len(row)!=9 or row[7] not in ('A','B','C'):continue
        t,T,tag,S,n,m,n2,meth,n3=row
        if tag!='a' or n!='c' or n2!='b' or n3!='d':raise ValueError('Changed Harned table layout')
        out.append([float(t),float(m),meth,S.endswith('*'),float(S.rstrip('*'))])
    assert len(out)==109 and len({(r[0],r[1]) for r in out})==66, ('Harned count',len(out))
    return out


def cold_table(pdf):
    txt=subprocess.run(['pdftotext','-layout',str(pdf),'-'],capture_output=True,check=True,encoding='utf-8').stdout.replace('−','-')
    rows=[]
    for line in txt.splitlines():
        a=line.split()
        if len(a)!=15 or not re.fullmatch(r'-?\d+\.\d+c?',a[0]) or a[8]!='×' or a[13]!='×':continue
        t,T,s,ph,p,ta,dic,k=a[:8]; t=float(t.removesuffix('c'))
        if abs(float(T)-273.15-t)>.001:raise ValueError('temperature mismatch')
        khprint=float(k)*10**int(a[9][2:]); raw=(float(dic)-float(ta))/int(p)
        # Bailey rounds its inputs and its printed K* independently.
        if abs(raw-khprint)>0.00018:raise ValueError((raw,khprint))
        rows.append([t,float(s),int(p),float(ta),float(dic),float(ph),khprint])
    assert len(rows)==25 and rows[-1][:3]==[21.8,34.9,3075] and sum(row[0]<0 for row in rows)==24,('Bailey count',len(rows))
    return rows


def external_table(content):
    out=[]
    for r in cells(content):
        if len(r)!=12:continue
        if r[1::2]!=['a','d','c','e','b','f']:raise ValueError('Changed He-Morse table layout')
        T,p,rho,mCO2,mNaCl,gamma=map(float,r[::2]);out.append([T,p,rho,mCO2,mNaCl,gamma])
    if len(out)!=31 or out[0] != [273.15,96.6,1.0214,63.6,.5,1.18]:raise ValueError('He-Morse record count or dimension mismatch')
    return out


def build(d):
    return {'harned1943_columns':['T_C','NaCl_mol_per_kg_water','series','source_flag_star','100_times_Kstar_mol_per_kg_water_per_atm'],'harned1943_rows':warm_table((d/'harned-table.html').read_text()),'bailey2018_columns':['T_C','NaCl_g_per_kg_solution','pCO2_microatm','TA_micromol_eq_per_kg_water','DIC_micromol_C_per_kg_water','pH_FREZCHEM_not_measured','Kstar_printed_mol_per_kg_water_per_atm'],'bailey2018_rows':cold_table(d/'bailey.pdf'),'he_morse1993_columns':['temperature_K','100_times_CO2_partial_pressure_atm','solution_density_g_per_cc','1000_times_CO2_mol_per_kg_water','NaCl_mol_per_kg_water','activity_coefficient_CO2_reported'],'he_morse1993_rows':external_table((d/'hemorse-table.html').read_text())}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=pathlib.Path,required=True);p.add_argument('--output',type=pathlib.Path,required=True);a=p.parse_args()
    a.output.write_text(json.dumps(build(a.inputs),ensure_ascii=False,separators=(',',':'))+'\n')
