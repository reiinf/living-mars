"""Independent, standard-library resistance fit; no D, zcorr or held-out J calibration.
Usage: python3 resistance.py ../observations/hudson-runs.csv
"""
from itertools import combinations
from collections import Counter, defaultdict
from statistics import median, mean
from math import exp, log, sqrt, fsum
from pathlib import Path
import csv, json, sys

def ice(t): return exp(9.550426-5723.265/t+3.53068*log(t)-.00728332*t)
def liquid(t):
    from math import tanh
    return exp(54.842763-6763.22/t-4.210*log(t)+.000367*t+
               tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*log(t)+.014025*t))

def read(path):
    out=[]
    for r in csv.DictReader(Path(path).read_text().splitlines()):
        for k in ('P_Pa','thickness_m','Tice_K','Tair_K','RH_pct','J_kg_m2_s','mean_c','delta_rho_kg_m3'):
            r[k]=float(r[k])
        p=r['P_Pa']
        cat=r['group']
        r['pgroup']= '300' if p<400 else '600' if p<1000 else '1200' if p<2000 else '3000' if p<4000 else '5900'
        r['lgroup']=str(min((1,2,5,10),key=lambda l:abs(l-r['thickness_m']*100)))
        r['datum']=r['run_id']; r['steel']=r['chamber']=='steel_warm'
        r['kind']=('dev' if cat=='warm_CO2_600' or int(r['table'])==3 and p<2000 else
                   'cold' if cat=='cold_CO2_600' else 'high' if int(r['table'])==3 else 'other')
        out.append(r)
    return out

M=.01801528; R=8.314462618
def gradient(r,correction,ti_shift=0):
    # Published endpoint density difference comes from measurements; do not refit temp/humidity.
    a=r['delta_rho_kg_m3']; t=r['Tice_K']; ta=r['Tair_K']; rh=r['RH_pct']/100; p=r['P_Pa']
    a+=M/R*(ice(t+ti_shift)/(t+ti_shift)-ice(t)/t)
    if correction=='dilute':return a
    if correction=='massFraction':return a/(1-r['mean_c'])
    if correction=='stefan':
        xi=ice(t+ti_shift)/p; xa=rh*ice(ta)/p
        if not (0<=xi<1 and 0<=xa<1):raise ValueError((xi,xa))
        # Isothermal stagnant carrier mole-fraction limit for sensitivity ONLY.
        return a*(log(1-xa)-log(1-xi))/(xi-xa) if abs(xi-xa)>1e-12 else a/(1-xi)
    raise ValueError(correction)

def basis(r, gap, bulk, exponent=1.5, lshift=0):
    p=r['P_Pa']/600.; th=(r['Tice_K']+r['Tair_K'])/(2*260)
    l=max(0.,r['thickness_m']+lshift)/.05
    g={'fixed':[1.], 'molecular':[p/th**exponent], 'blend':[1.,p/th**exponent], 'absent':[]}[gap]
    b={'const':[l], 'fick':[l*p/th**exponent], 'wall':[l/th**.5],
       'mixed':[l*p/th**exponent,l/th**.5],
       'nogeom':[1.], 'isomixed':[l,l*p]}[bulk]
    return g+b
def linear(A,b):
    # Small Gaussian elimination with partial pivoting.
    n=len(b); aug=[list(r)+[v] for r,v in zip(A,b)]
    for j in range(n):
        k=max(range(j,n),key=lambda i:abs(aug[i][j]))
        if abs(aug[k][j])<1e-12*max(1e-20,max(abs(z) for rr in A for z in rr)):return None
        aug[j],aug[k]=aug[k],aug[j]; c=aug[j][j]; aug[j]=[z/c for z in aug[j]]
        for k in range(n):
            if k!=j:
                c=aug[k][j]; aug[k]=[x-c*y for x,y in zip(aug[k],aug[j])]
    return [r[-1] for r in aug]
def wts(rows, strat=True):
    ps={r['pgroup'] for r in rows}
    keys=Counter((r['pgroup'],r['date']) for r in rows)
    d=Counter(k[0] for k in keys)
    return [1/(len(ps)*d[r['pgroup']]*keys[r['pgroup'],r['date']]) if strat else 1/len(rows) for r in rows]
def fit(rows, gap, bulk, corr='dilute', *, strat=True, expn=1.5):
    xs=[basis(r,gap,bulk,expn) for r in rows]
    obs=[gradient(r,corr)/r['J_kg_m2_s'] for r in rows]; n=len(xs[0]);w=wts(rows,strat)
    # minimize weighted ((Rmodel-Robs)/Robs)^2 on *training dates only*; separate scorer uses flux.
    z=[[a/v for a in x] for x,v in zip(xs,obs)]
    ranges=range(n); best=None
    for m in range(1,n+1):
        for js in combinations(ranges,m):
            normal=[[sum(ww*zz[i]*zz[j] for zz,ww in zip(z,w)) for j in js] for i in js]
            rhs=[sum(ww*zz[i] for zz,ww in zip(z,w)) for i in js]
            vals=linear(normal,rhs)
            if vals is None or any(v<0 for v in vals):continue
            co=[0.]*n
            for j,v in zip(js,vals):co[j]=v
            loss=sum(ww*(sum(a*b for a,b in zip(co,zz))-1)**2 for zz,ww in zip(z,w))
            if best is None or loss<best[0]:best=(loss,co)
    if best is None:raise ArithmeticError('no nonnegative solution')
    return best[1]
def predict(r,gap,bulk,co,corr,ti_shift=0,lshift=0,expn=1.5):
    return gradient(r,corr,ti_shift)/sum(x*y for x,y in zip(co,basis(r,gap,bulk,expn,lshift)))
def score(rows, pred, strat=True):
    if not rows:return None
    w=wts(rows,strat)
    j=[r['J_kg_m2_s'] for r in rows]
    return {'runs':len(rows),'dates':len(set(r['date'] for r in rows)), 'ln_abs':sum(wi*abs(log(p/o)) for wi,p,o in zip(w,pred,j)),
            'ln_bias':sum(wi*log(p/o) for wi,p,o in zip(w,pred,j)), 'mae_mg_m2_s':sum(wi*abs(p-o)*1e6 for wi,p,o in zip(w,pred,j)),
            'bias_mg_m2_s':sum(wi*(p-o)*1e6 for wi,p,o in zip(w,pred,j))}
def rounding(a):
    if isinstance(a,dict):return {k:rounding(v) for k,v in a.items()}
    if isinstance(a,list):return [rounding(v) for v in a]
    if isinstance(a,float):return round(a,10)
    return a
def main(path):
    allrows=read(path)
    dev=[r for r in allrows if r['kind']=='dev'];held=[r for r in allrows if r['kind']=='high'];cold=[r for r in allrows if r['kind']=='cold']
    support={name:[r['run_id'] for r in rr] for name,rr in [('development',dev),('high_pressure',held),('cold',cold)]}
    def sel(d,query):return [r for r in d if query(r)]
    target={'pressure':held,'p2917':sel(held,lambda r:r['pgroup']=='3000'),'p5890':sel(held,lambda r:r['pgroup']=='5900'),'cold':cold}
    sizes=dict((k,len(v)) for k,v in support.items());assert sizes=={'development':36,'high_pressure':7,'cold':5},sizes
    # audit operates independently: absolute resistance fit, not the production nonlinear solve.
    G=('fixed','molecular','blend','absent');B=('nogeom','const','fick','wall','mixed');C=('dilute','massFraction','stefan')
    summary=[]; primary={}
    for gap in G:
        for bulk in B:
            for corr in C:
                co=fit(dev,gap,bulk,corr)
                scores={k:score(rows,[predict(r,gap,bulk,co,corr) for r in rows]) for k,rows in target.items()}
                summary.append({'gap':gap,'bulk':bulk,'corr':corr,'co_res_s_m':co,'pressure':scores['pressure']['ln_abs'],'cold':scores['cold']['ln_abs']})
                if gap=='fixed' and corr=='dilute':
                    primary[bulk]={'co_res_s_m':co,'metrics':scores,'rows':[{ 'id':r['datum'],'pred_mg_m2_s':1e6*predict(r,gap,bulk,co,corr),'meas_mg_m2_s':1e6*r['J_kg_m2_s']} for r in held+cold]}
    # Whole geometry level left out (within warm 600 and same lab; not independent source).
    lcv={}
    warm=sel(dev,lambda r:r['pgroup']=='600')
    for b in B:
        groups=[]
        for l0 in ('1','2','5','10'):
            train=[r for r in warm if r['lgroup']!=l0];test=[r for r in warm if r['lgroup']==l0]
            co=fit(train,'fixed',b);groups.append({'L_cm':float(l0),**score(test,[predict(r,'fixed',b,co,'dilute') for r in test])})
        lcv[b]={'per_L':groups,'equal_L_ln_abs':mean(g['ln_abs'] for g in groups)}
    # How much can rankings and coefficients depend on one training chamber date, held T/L precision?
    stress={}
    for b in ('const','fick','mixed'):
        gap='fixed';corr='dilute';sens=[]
        for d in sorted({r['date'] for r in dev}):
            tr=sel(dev,lambda r:r['date']!=d);co=fit(tr,gap,b,corr)
            sens.append({'left':d,'score':score(held,[predict(r,gap,b,co,corr) for r in held])['ln_abs'],'co':co})
        co=fit(dev,gap,b,corr)
        reps=[]
        for dt in [-.46,0,.46]:
            for dl in [-.001,0,.001]:
                reps.append(score(held,[predict(r,gap,b,co,corr,dt,dl) for r in held])['ln_abs'])
        cold_gap=[]
        for keep in ('all','steel'):
            tr=dev if keep=='all' else [r for r in dev if r['steel']]
            c=fit(tr,gap,b,corr);cold_gap.append([keep,score(cold,[predict(r,gap,b,c,corr) for r in cold])['ln_abs']])
        stress[b]={'dev_leave_date_scores':sens,'held_common_Tice_plusminus_046_L_plusminus_1mm_ln_abs_range':[min(reps),max(reps)],'cold_with_without_dev_plastic':cold_gap}
    def identity(r):
        # q=uncoated resistance a0+a1p + l*(b0+b1p), ambiguity delta*(l−1)*(p−1).
        return (r['thickness_m']/.05-1)*(r['P_Pa']/600-1)
    # Two explicitly hypothetical nonnegative bed/chamber allocations; neither fitted to holdouts.
    # (a0,a1,b0,b1) in s/m. At p=1 same 20 s/m exterior +100 s/m at 5 cm inside.
    # If new settings move off both arms, J differs despite identical measurements on ideal arms.
    AA=[0.,20.,45.,55.];BB=[20.,0.,25.,75.]
    def rtot(p,l,co):a0,a1,b0,b1=co;return a0+a1*p+l*(b0+b1*p)
    def ambvalue(r):
        p=r['P_Pa']/600;l=r['thickness_m']/.05
        a,b=[rtot(p,l,c) for c in (AA,BB)]
        return {'id':r['datum'],'deltaR':b-a,'relJ':a/b-1,'identity':identity(r)}
    idrows=[ambvalue(r) for r in warm+sel(dev,lambda r:r['pgroup']!='600')+held]
    alt=[]
    for p,l in ((1,1),(10,1),(1,4),(10,.2),(10,4),(.5,.2),(.5,4)):
        alt.append({'p_Pa':p*600,'l_m':l*.05,'a_res_s_m':rtot(p,l,AA),'b_res_s_m':rtot(p,l,BB),'b_over_a_J':rtot(p,l,AA)/rtot(p,l,BB)})
    # Same pressure/dates and similar 5 cm runs: distinguishable signal vs uncontrolled scatter.
    hi6=target['p5890'];paired={}
    for date in sorted({r['date'] for r in hi6}):
        rr=sel(hi6,lambda r:r['date']==date);assert len(rr)==2
        cond=[r['thickness_m']*r['J_kg_m2_s']/r['delta_rho_kg_m3'] for r in rr]
        paired[date]={'flux_max_min':max(r['J_kg_m2_s'] for r in rr)/min(r['J_kg_m2_s'] for r in rr),'conductance_x_L_max_min':max(cond)/min(cond)}
    consistency={}
    for label, func in [('overIce',ice),('overLiquid',liquid)]:
        diffs=[]
        for r in allrows:
            ti,ta,rh=r['Tice_K'],r['Tair_K'],r['RH_pct']/100
            dr=M/R*(ice(ti)/ti-rh*func(ta)/ta)
            diffs.append(abs(dr-r['delta_rho_kg_m3']))
        consistency[label]={'median_abs_g_m3':median(diffs)*1000,'max_abs_g_m3':max(diffs)*1000}
    return rounding({'base':'32d8471f6f6bec379ed994047895d3c48f7d0b22','support':support,
        'method':'Relative squared resistance residual on equal P groups, then equal dates, then equal runs in date; report flux absolute log plus signed/absolute SI.',
        'primary':primary,'same_lab_leave_thickness_out':lcv,'gap_and_composition_stress':summary,
        'uncertainty':stress,'formal_composition_basis_diagnostic':consistency,'high_pressure_same_date_pairs':paired,
        'geometry_ambiguity':{'label':'conditional isothermal counterexample, not fit or estimate','coeff_s_per_m':[AA,BB],'coeff_order':['external constant','external linear p','bulk constant at 5cm','bulk linear p at 5cm'],
        'max_abs_J_disagreement_real_warm_design_fraction':max(abs(r['relJ']) for r in idrows),
        'max_abs_normalized_cross_term':max(abs(r['identity']) for r in idrows),'design_rows':len(idrows),'crossed':alt}})
if __name__=='__main__':print(json.dumps(main(sys.argv[1]),ensure_ascii=False,indent=2))
