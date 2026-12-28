"""Reproduce the SI subset of Chevrier et al. 2008 Table 2 from a verified subset of measured facts
in native units (NATIVE_FIELDS); excludes the paper's model-corrected flux. Table facts only; neither
artwork nor full publisher text is distributed. No use of their fitted D or D'.
"""
import csv,sys,pathlib,io
from decimal import Decimal as D
HERE=pathlib.Path(__file__).parent
FIELDS='source run_id material group thickness_m P_nominal_Pa Tice_plateau_K Tice_end_K Tair_K RH_start_pct RH_end_pct duration_s t2_s E_raw_mm_h J_out_kg_m2_s'.split()
NATIVE_FIELDS='L_mm replicate duration_min Ti_plateau_K Ti_end_K Ta_K RH_start_pct RH_end_pct t2_min E_raw_mm_h'.split()
NATIVE_DATA='''
2 1 141 262.9 263.6 273.1 5.4 34.3 n.d. 0.921
2 2 141 265.2 265.4 273.1 5.0 31.4 n.d. 0.483
2 3 141 265.9 269.0 273.1 4.2 33.7 n.d. 0.464
2 4 142 263.6 264.8 273.1 4.1 34.5 n.d. 0.807
2 5 141 264.3 265.5 273.1 3.5 32.5 n.d. 0.599
5 1 141 268.2 267.2 272.7 2.8 30.3 n.d. 0.229
5 2 125 264.8 265.1 272.8 4.5 23.9 n.d. 0.455
5 3 125 264.6 265.1 272.9 4.4 28.5 n.d. 0.485
10 1 137 266.9 267.1 272.5 2.3 24.4 4 0.207
10 2 141 266.2 266.6 272.5 1.8 23.6 4 0.215
10 3 141 269.1 268.8 272.6 2.0 24.5 3 0.143
10 4 141 266.9 266.5 272.6 1.4 23.3 4 0.151
15 1 142 270.9 270.4 272.7 2.3 27.1 5 0.088
15 2 200 267.0 267.2 272.9 2.7 24.9 7 0.185
15 3 159 271.4 270.3 273.0 2.2 23.0 n.d. 0.098
15 4 150 269.6 275.8 272.9 4.6 25.3 10 0.130
20 1 145 268.1 268.0 273.5 3.7 19.5 n.d. 0.157
20 2 142 271.2 269.9 273.2 3.4 21.1 4 0.099
20 3 150 273.0 271.5 273.3 3.5 21.7 n.d. 0.049
20 4 142 269.0 267.8 273.4 2.7 22.3 10 0.131
20 5 148 269.7 268.8 273.1 3.9 22.3 n.d. 0.108
20 6 142 269.2 268.3 272.9 1.3 10.4 12 0.086
30 1 141 268.2 267.8 272.9 5.5 20.4 11 0.121
30 2 141 269.6 269.1 272.4 1.3 10.8 14 0.063
30 3 141 273.6 272.2 272.7 1.6 12.0 16 0.027
30 4 141 269.4 269.4 273.0 1.4 9.7 16 0.062
40 1 141 271.7 271.4 273.3 1.6 7.4 45 0.036
40 2 141 269.8 270.0 272.9 1.7 7.6 46 0.048
40 3 121 267.9 268.0 272.8 1.3 6.9 46 0.052
40 4 141 269.4 268.9 272.7 1.3 6.7 42 0.050
50 1 142 269.6 270.5 272.6 1.6 4.4 75 0.052
50 2 142 270.2 270.6 272.7 1.4 4.6 90 0.039
50 3 203 271.1 271.4 272.8 2.4 6.8 95 0.018
60 1 242 270.3 270.6 272.4 3.1 9.3 140 0.023
60 2 246 270.5 270.1 272.4 4.2 11.5 140 0.022
60 3 241 272.8 273.0 272.6 2.8 7.4 140 0.013
75 1 411 271.2 271.1 272.9 1.5 6.1 200 0.018
75 2 399 271.2 271.6 272.1 3.4 10.4 n.d. 0.012
75 3 441 271.1 271.2 272.5 2.6 8.5 230 0.015
'''
def rows(lines):
    out=[]
    for l in lines:
        if not l.strip():continue
        L,idx,duration,Ti,Tend,Ta,rh0,rh1,t2,Es=l.split()
        group='shallow_diagnostic' if int(L)<10 else ('clay_development' if int(L)<=30 else 'clay_thickness_holdout')
        out.append(['Chevrier2008',f'C08-L{L}-r{idx}','Panther_Creek_montmorillonite_lt63um',group,str(D(L)/1000),'700',Ti,Tend,Ta,rh0,rh1,str(int(duration)*60),'' if t2=='n.d.' else str(int(t2)*60),Es,f'{D(Es)*D(917)/3600000:.11f}'])
    assert len(out)==39
    return out
def dump(xs):
    buf=io.StringIO();w=csv.writer(buf,lineterminator='\n');w.writerow(FIELDS);w.writerows(xs);return buf.getvalue()
if __name__=='__main__':
    s=dump(rows(NATIVE_DATA.splitlines()))
    if '--check' in sys.argv:assert s==(HERE/'chevrier-clay-runs.csv').read_text()
    else:(HERE/'chevrier-clay-runs.csv').write_text(s)
