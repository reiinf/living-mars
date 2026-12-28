"""Reproduce the numeric, SI-normalised flux inputs from the Caltech author's PDF.
The PDF is not distributed. Run with a local source copy; see sources.json.
"""
import csv, re, subprocess, hashlib, sys, pathlib
from decimal import Decimal as D
from io import StringIO
HERE=pathlib.Path(__file__).parent
H07_SHA='bd39ceebbd18497ff5a1ceee957dc105e99a4902b862313e2ead5dd290cdc1c1'
fields='source table run_id date material group gas nominal_T_K thickness_m P_Pa Tice_K Tair_K RH_pct J_kg_m2_s mean_c delta_rho_kg_m3 chamber'.split()
def lines(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=H07_SHA:raise ValueError('Hudson 2007 PDF digest mismatch')
    return subprocess.check_output(['pdftotext','-layout',str(pdf),'-']).decode().replace('\x01','-').splitlines()
def extract(ls):
    out=[]
    for tab in [2,3,4]:
        start=next(i for i,s in enumerate(ls) if s.startswith('Table %d. Experimental'%tab))
        sec=ls[start+1:]
        if tab==2:mat='beads40_70um'
        if tab==3:mat='beads40_70um'
        seen=0; gas='CO2'; nominal=263
        for line in sec:
            if re.fullmatch(r'\s+a\s*',line):break
            m=re.search(r'(\d+\s+(?:Jan|Feb|Mar|Apr|Sep|Oct|Nov|Dec))\w?\s+((?:\d+(?:\.\d+)?\s+){8,})',line)
            if not m:continue
            prefix=line[:m.start()].strip()
            date=m.group(1).replace(' ','-')
            nums=m.group(2).split()
            if tab==2 and prefix:
                nominal=253 if '20°C' in prefix else 263
                gas='N2' if 'N2' in prefix else 'CO2'
            if tab==4 and prefix:
                if prefix.startswith('Frit'):mat='sintered_glass'
                elif prefix.startswith('JSC'):mat='JSC_Mars_1'
                elif 'loose' in prefix:mat='dust_loose'
                elif 'packed' in prefix:mat='dust_packed'
                else:raise ValueError(prefix)
            dz,p,ti,ta,rh,j,c,dr=nums[:8]
            if tab==2:
                group='warm_CO2_600' if nominal==263 and gas=='CO2' else ('cold_CO2_600' if gas=='CO2' else 'warm_N2_600')
            elif tab==3:group='pressure_'+str(min([294,1173,2917,5880],key=lambda x:abs(x-float(p))))
            else:group=mat
            chamber='lucite_cold' if nominal==253 else ('plastic_warm_Sept' if tab==2 and date in ('16-Sep','22-Sep') else ('not_explicit' if tab==4 else 'steel_warm'))
            seen+=1
            r=['Hudson2007',str(tab),f'H07-T{tab}-{seen:02d}',date,mat,group,gas,str(nominal),str(D(dz)/100),p,ti,ta,rh,f'{D(j)*D("0.000001"):.8f}',c,f'{D(dr)/1000:.5f}',chamber]
            out.append(dict(zip(fields,r,strict=True)))
        if seen not in {2:{42},3:{10},4:{33}}[tab]:raise ValueError((tab,seen))
    return out
def dump(rows):
    f=StringIO(newline='');w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(rows);return f.getvalue()
if __name__=='__main__':
    rows=extract(lines(pathlib.Path(sys.argv[1]))); s=dump(rows)
    if '--check' in sys.argv:
        assert s==(HERE/'hudson-runs.csv').read_text()
    else:(HERE/'hudson-runs.csv').write_text(s)
    print(f'{len(rows)} SI data rows')
