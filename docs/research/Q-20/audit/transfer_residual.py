"""Diagnostic *after* holdout: residual apparatus/material resistance for JSC.
Not a fitted predictor, not evidence that these numerical residuals are a gas gap.
No measured look-up of a boundary resistance in the external laboratory.
"""
import csv,math,json,sys
from statistics import median
from pathlib import Path
import resistance
def run(o):
    data=resistance.read(o/'hudson-runs.csv')
    dev=[r for r in data if r['material']=='JSC_Mars_1']
    D=[r['thickness_m']*r['J_kg_m2_s']/r['delta_rho_kg_m3'] for r in dev]
    # Equal weight to day before grouping all means/medians.
    dates=sorted({r['date'] for r in dev}); d=median(median(x for row,x in zip(dev,D) if row['date']==date) for date in dates)
    external=list(csv.DictReader((o/'chevrier-jsc-fig3.csv').read_text().splitlines()));out={}
    for L in (.005,.02):
        rows=[];ratios=[]
        for r in external:
            if abs(float(r['thickness_m'])-L)>1e-8:continue
            t=float(r['Ts_plot_K']);j=float(r['J_gross_kg_m2_s'])
            # Study-wide ambient estimate only, not a held-run sensor. Isothermal as in main branch.
            grad=(resistance.ice(t)-37.)*resistance.M/(resistance.R*t)
            R_obs=grad/j; res=R_obs-L/d
            rows.append({'id':r['run_id'],'apparent_total_resistance_s_m':R_obs,'unexplained_resistance_s_m':res})
        out[str(L)]={'n':len(rows),'min_unexplained_s_m':min(a['unexplained_resistance_s_m'] for a in rows),'median_unexplained_s_m':median(a['unexplained_resistance_s_m'] for a in rows),'max_unexplained_s_m':max(a['unexplained_resistance_s_m'] for a in rows),'rows':rows}
    return {'development':'Hudson JSC, four samples on two dates, median of within-date median Dapp = J L / delta_rho (no decomposition of source apparatus)','dev_dates':dates,'D_app_m2_s':d,'external_assumptions':'Chevrier figure 3, 5 and 20 mm, nine readable observations at Ts ≥264 K, same nominal material; gross J, nominal H2O pressure 37 Pa, use plotted Ts as both front and ambient T. No peer-source R fitted/used. Residual could be chamber, material, boundary or nonice mass. Crossed design needed.','external_diagnostic':out}
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=2,allow_nan=False))
