"""Independent Q20 reference geometry/energy checks. SI, kg of H2O per full m².
Dry, homogeneous isotropic bed unless flagged. No site data or live state.
Run: python3 oracle.py --output results.json
"""
from math import exp, log, log1p, pi, sqrt, fsum, ceil
from pathlib import Path
import argparse, csv, json
from statistics import median

RG = 8.31446261815324
MW, MCO2 = .01801528, .0440095
RV, RD = RG/MW, RG/MCO2
LS = 2.833e6  # J/kg, reference phase enthalpy in the lab oracle (Hudson 2009 §2.4)
RHO_ICE = 918.0
D_REF = .1654e-4 # m²/s H2O/CO2 in free gas at 273.15 K and 101300 Pa

def pice(t):
    if not 110 < t <= 273.16:
        raise ValueError('ice saturation fit requires 110 < T <= 273.16 K in this experiment')
    return exp(9.550426 - 5723.265/t + 3.53068*log(t) - .00728332*t)

def rhoice(t):
    return pice(t)/(RV*t)

def dm(t, p):
    if min(t,p)<=0: raise ValueError("positive T, total P required")
    return D_REF * (t/273.15)**1.5 * (101300/p)

def dk(t,r):
    if t<=0 or r<0: raise ValueError("positive T, nonnegative R required")
    return 2*r/3 * sqrt(8*RV*t/pi)

def transport(t,p,r,phi=.42,tau=1.8):
    """Effective diffusivity multiplying pore-gas density gradient on total area.
    tau is obstruction tortuosity (not geometrical length ratio). Same geometry
    factor for both terms is an assumption. Do not feed fitted bulk D here.
    """
    if not 0<=phi<=1 or tau<1: raise ValueError("0<=phi<=1; tau>=1")
    k,m=dk(t,r),dm(t,p)
    return phi/tau * (m*k/(m+k))

def solve(fn,lo,hi):
    a,b=fn(lo),fn(hi)
    if a==0: return lo
    if b==0: return hi
    if a*b>0: raise ValueError("no root bracket")
    for _ in range(90):
        mid=(lo+hi)/2
        if fn(mid)*a<=0: hi=mid
        else: lo=mid
    return (lo+hi)/2

def cap_identification():
    # Entirely synthetic data point, equal D at p0 and T0. Unknown geometric r.
    d0,p0,t0,phi=4e-4,600,250,.42
    rows=[]
    for r_um in (5,10,20,50,100):
        r=r_um*1e-6
        g=d0*(1/dm(t0,p0)+1/dk(t0,r)); tau=phi/g
        assert tau>=1
        rows.append(dict(r_um=r_um,tau=tau,geom=g,
            Dbulk_m2_s_at_250K={str(p):transport(t0,p,r,phi,tau) for p in (300,600,700,1200,3000,5000,6000,20000)}))
    pstar=600
    mach_dm=dm(t0,pstar)
    r_equal=1.5*mach_dm/sqrt(8*RV*t0/pi)
    r_min=1.5/( (phi/d0-1/mach_dm) * sqrt(8*RV*t0/pi) )
    return dict(note='synthetic same point, not measured pore radius or fitted planetary bed',Dtarget_m2_s=d0,P_Pa=p0,T_K=t0,phi=phi,
        free_D_at_260K_600Pa_cm2_s=dm(260,600)*1e4,equal_wall_molecular_radius_um=r_equal*1e6,
        min_radius_if_tau_ge_1_um=r_min*1e6,rows=rows)

def concentration_factor(x0,x1):
    """Isothermal ideal binary carrier with zero molar flux, no pore wall interactions.
    Factor over the dilute linear mole-fraction difference. Sensitivity, not
    exact for an unknown mixture of Knudsen, viscous advection and delta T.
    """
    if not (0<=x0<1 and 0<=x1<1): raise ValueError('invalid mole fraction')
    if x0==x1: return 1/(1-x0)
    return -log1p((x1-x0)/(1-x1))/(x0-x1)

def slab_series(fo):
    """Dimensionless dry slab response: pore density step at x=0, right held at
    initial value. J*=J/(D_bulk dc/L); M*=M/(phi*L*dc); Fo=D_bulk*t/(phi*L²).
    M_positive enters at left and leaves at right. Valid for Fo>0; t=0
    source jump has singular point flux (finite integral)."""
    if fo<=0: raise ValueError('strictly positive Fourier number')
    nmax=max(5,ceil(sqrt(40/(pi*pi*fo))))
    terms=[(n,exp(-pi*pi*n*n*fo)) for n in range(1,nmax+1)]
    jin=1+2*fsum(e for n,e in terms)
    jout=1+2*fsum((-1)**n*e for n,e in terms)
    mi=fo+1/3-2/pi**2*fsum(e/n**2 for n,e in terms)
    mo=fo-1/6-2/pi**2*fsum((-1)**n*e/n**2 for n,e in terms)
    return dict(flux_in=jin,flux_out=jout,M_in=mi,M_out=mo,M_stored=mi-mo)

def slab_fv(n=32,fo=0.25,sign=1, c0=0):
    """Explicit centered cells; initialized uniformly c0; end c0 and c0+sign.
    Differential values expressed per unit gradient amplitude (not absolutes).
    Neumann outward check never adds water beyond signed boundary ledgers.
    """
    dx=1/n
    steps=ceil(fo/(.24*dx*dx)); h=fo/steps
    c=[float(c0)]*n; m_in=m_out=0.
    for _ in range(steps):
        j=[2*(c0+sign-c[0])/dx]+[(x-y)/dx for x,y in zip(c,c[1:])]+[2*(c[-1]-c0)/dx]
        m_in+=h*j[0]; m_out+=h*j[-1]
        c=[x+h/dx*(a-b) for x,a,b in zip(c,j,j[1:])]
    stored=sum(x-c0 for x in c)/n
    return dict(n=n,steps=steps,flux_in=2*(c0+sign-c[0])/dx,flux_out=2*(c[-1]-c0)/dx,M_in=m_in,M_out=m_out,M_stored=stored,mass_residual=m_in-m_out-stored,min_c=min(c),max_c=max(c))

def transient_outputs():
    # Same parameters as H09 separate empty-bed preliminary measurement, not an
    # H09 simulation: no thermal gradient, adsorption, wall ice, or phase lag.
    L=.05; db=4.7e-4; phi=.42; scale=phi*L*L/db
    rows=[]
    for fo in (.05,.1,.25,1.0):
        exact=slab_series(fo)
        grids=[]
        for n in (8,16,32,64):
            res=slab_fv(n,fo)
            grids.append(dict(n=n,max_flux_error=max(abs(res[k]-exact[k]) for k in ('flux_in','flux_out')),
                max_mass_error=max(abs(res[k]-exact[k]) for k in ('M_in','M_out','M_stored')),mass_residual=res['mass_residual']))
        rows.append(dict(Fo=fo,t_seconds=fo*scale,exact=exact,grids=grids))
    # Characteristic diffusion response of gas only; source is a step held by a reservoir.
    t95=solve(lambda f:slab_series(f)['flux_out']-.95,.05,1)*scale
    return dict(note='dimensionless analytical + separate explicit FV; no adsorption or evolving phase',L_m=L,phi=phi,bulk_D_m2_s=db,
                seconds_per_Fo=scale,lag_s=scale/6,steady95pct_out_s=t95,rows=rows)

def front_mass(dt,drho,r0,b,initial_ice,energy_j=float('inf')):
    """Quasisteady positive sublimation with R=R0+b*m (m in kg/m²).
    R0 s/m; b s m/kg; ∫R dm = delta_rho*t [kg s /m³]. Source prescribed
    T maintained, d(m)/dt = drho/R, limited by available phase enthalpy.
    Donor m and total usable heat are explicit; receiver is an external sink.
    An integrated heat budget caps possible cumulative sublimation; with b>0
    and heat delivered over time the min is an upper bound, not a coupled
    temperature solution. Our constant-power example uses b=0.
    """
    if min(dt,drho,b,initial_ice,energy_j)<0 or r0<=0: raise ValueError('invalid or negative inputs')
    drive=drho*dt
    raw=2*drive/(r0+sqrt(r0*r0+2*b*drive))
    used=min(raw,initial_ice,energy_j/LS)
    return dict(drive_unlimited_kg_m2=raw,transferred_kg_m2=used,ice_remaining_kg_m2=initial_ice-used,heat_J_m2=LS*used,Rfinal_s_m=r0+b*used)

def geometry_output():
    # Synthetic mantle, not a reconstruction of settling or grain porosity.
    p,t,r,phi,tau=700.,250.,10e-6,.42,1.8
    db=transport(t,p,r,phi,tau); d_air=dm(t,p)
    L=.05; drho=rhoice(t)*(1-.1)
    r0=L/db
    cases={'settling_or_fixed_L':(0,None),'static_cover_free_gap':(1/(RHO_ICE*d_air),RHO_ICE),
      'dry_matrix_at_front_Si_1':(1/(RHO_ICE*phi*db),RHO_ICE*phi),
      'dry_matrix_at_front_Si_0.25':(1/(RHO_ICE*phi*.25*db),RHO_ICE*phi*.25)}
    rows={}
    for name,(b,icevol) in cases.items():
        diag=front_mass(86400*30,drho,r0,b,50)
        diag.update(added_resistance_s_m=b*diag['transferred_kg_m2'],new_exposed_thickness_m=0 if icevol is None else diag['transferred_kg_m2']/icevol)
        rows[name]=diag
    return dict(note='four separate geometries, same 50 kg/m² finite initial ice, prescribed constant T/external vapor; no unbudgeted heat in world',P_Pa=p,T_K=t,
       phi=phi,tau=tau,r_um=r*1e6,L_m=L,dbulk_m2_s=db,dair_m2_s=d_air,drho_kg_m3=drho,days=30,rows=rows,
       energy_cap_one_day=front_mass(86400,drho,r0,0,50,86400*.25))

def closed_cell(t0=250.,ice0=.002,v0=0.,head_m=1.,p_dry0=700.,csol=250.,duration=21600.,step=5.):
    """Lumped ideal closed H2O/CO2/solid at one T; instantaneous temperature equilibrium.
    Fixed V, negligible changing condensed volume; only U conserved, NOT phase
    enthalpy Lh. The open-flow chamber is a separate calculation.
    Reference condensed internal energy zero; Lh-u_sub = Rv*T (negligible p*v_ice).
    Heat capacities ci/cvv/cvd and csol positive & constant; educational reference,
    not a vertical thermal integration or an observed heat budget. Chamber receipt
    equals front loss only under the explicit quasi-steady zero pore-storage limit.
    """
    if not 150<=t0<=260 or min(ice0,v0,p_dry0,csol,duration)<0 or min(head_m,step)<=0: raise ValueError('invalid cell')
    ref=250.; ci,cvv,cvd=1950.,1400.,620.; ls0=LS; lu0=ls0-RV*ref
    mdry=p_dry0*head_m/(RD*t0); wt=ice0+v0
    def cap(v): return csol+cvd*mdry+cvv*v+ci*(wt-v)
    def energy(T,v): return cap(v)*(T-ref)+lu0*v
    e0=energy(t0,v0)
    def temp(v): return ref+(e0-lu0*v)/cap(v)
    def diseq(v): return rhoice(temp(v))-v/head_m
    # If all finite donor would evaporate before saturation, no equilibrium ice remains.
    veq=wt if diseq(wt)>=0 else solve(diseq,0.,wt)
    v=v0; minice=ice0; maxerr=0.
    # RK2 in the scalar mass coordinate, direct energy→T. Bounds conserve finite donor;
    # equilibrium answer deliberately NOT supplied to the time-stepper.
    def rate(v):
        T=temp(v); pair=(mdry*RD+v*RV)*T/head_m
        if pair<=0: raise ValueError('need carrier/reference gas')
        G=transport(T,pair,1e-5)/.05
        return G*diseq(v)
    n=max(1,ceil(duration/step)); h=duration/n
    lo,hi=0.,wt
    def bound(x): return min(hi,max(lo,x))
    for _ in range(n):
        mid=bound(v+.5*h*rate(v)); v=bound(v+h*rate(mid))
        maxerr=max(maxerr,abs(energy(temp(v),v)-e0))
        minice=min(minice,wt-v)
    T=temp(v); qref=v-v0
    return dict(T0_K=t0,ice0_kg_m2=ice0,v0_kg_m2=v0,H_m=head_m,days=duration/86400,
        Tfinal_K=T,initial_dry_P_Pa=p_dry0,vfinal_kg_m2=v,icefinal_kg_m2=wt-v,
        vapor_P_Pa=v*RV*T/head_m,RHice=v/head_m/rhoice(T),signed_phase_mass_kg_m2=qref,
        final_sensible_change_J_m2=cap(v)*(T-ref)-cap(v0)*(t0-ref),reference_phase_energy_change_J_m2=qref*lu0,
        total_U_error_J_m2=maxerr,water_residual_kg_m2=v+(wt-v)-wt,min_ice_kg_m2=minice,
        analytic_eq_v_kg_m2=veq, analytic_eq_T_K=temp(veq),T_adapted_sat_kg_m3=rhoice(T),
        isothermal_eq_v_kg_m2=min(wt,head_m*rhoice(t0)),
        dry_mass_kg_m2=mdry,matrix_areal_heat_capacity_J_m2K=csol)

def equilibrium_depth(rho_g_m3,t_surface=268.,grad_k_m=1300.):
    """Ice saturation density equals given gas density; no dynamics, lateral
    heterogeneity, thermal diffusion or permeability fit. First crossing in a
    linear downward-cooling profile; 0 means already saturated at surface.
    """
    r=rho_g_m3/1000
    if r>=rhoice(t_surface):return 0.
    tf=solve(lambda T:rhoice(T)-r,155.,t_surface)
    return (t_surface-tf)/grad_k_m

def initial_frost(rho_air=.0016,thermal_gradient=1300.,surface_T=268.,length=.05,D=.00047):
    """Early quasi-steady illustrative diffusive deposition, NO unbudgeted live water.
    Downward coordinate. Maintained upper vapor; linear T; no distributed
    sinks above zf; fast local equilibrium with frost below it. A tangent
    from the inlet matches vapor density AND flux at the contact. No finite
    2D thermal pattern, boundary layer, humidity history or later pore blocking.
    Growth rates held at t=0 for comparison to 6h, NOT a transient prediction.
    Bottom residual incoming flux is explicitly caught by a cold plate.
    """
    L=length
    def density(z): return rhoice(surface_T-thermal_gradient*z)
    def slope(z):
        t=surface_T-thermal_gradient*z
        return -thermal_gradient*density(z)*(5723.265/t**2+2.53068/t-.00728332)
    if not density(L)-L*slope(L)<rho_air<density(0): raise ValueError('tangent not inside slab')
    zf=solve(lambda z:density(z)-z*slope(z)-rho_air,0.,L)
    def down(z): return -D*slope(max(z,zf))
    # First 10 x 5 mm of bed plus any remaining cold-end thickness.
    edges=[.005*i for i in range(11) if .005*i<L]+[L]; rows=[]
    for lo,hi in zip(edges,edges[1:]):
        rate=down(lo)-down(hi);fill_6h=rate*21600/(.42*RHO_ICE*(hi-lo))
        rows.append(dict(z1_m=lo,z2_m=hi,initial_deposition_kg_m2_s=rate,linear_first_6h_fill=fill_6h))
    rate=down(0);plate=down(L)
    return dict(note='sign now positive downward; supplied water and fixed thermal field; initial slope, not a 6h kinetic fit',initial_dry_contact_cm=100*zf,
        rho_air_g_m3=rho_air*1000,surface_flux_kg_m2_s=rate,plate_flux_kg_m2_s=plate,
        length_m=L,assumed_basal_T_K=surface_T-L*thermal_gradient,imposed_gradient_K_m=thermal_gradient,
        column_condensation_kg_m2_s=fsum(x['initial_deposition_kg_m2_s'] for x in rows),
        column_balance_kg_m2_s=rate-plate-fsum(x['initial_deposition_kg_m2_s'] for x in rows),
        peak_5mm_6h_fill_linear=max(x['linear_first_6h_fill'] for x in rows),slices=rows)

def frost_output():
    # H09 Table 1 at 24 h; depths and early max-filling range alone; not an ice mass curve.
    observed=( (.6,2.2,2.2),(.85,1.8,1.8),(1.1,.5,.5),(1.35,.1,.1),(1.6,0.,.1) )
    rows=[dict(sensor_g_m3=v,model_equilibrium_cm=100*equilibrium_depth(v),measured_depth_24h_cm_range=[a,b],
         if_sensor_1_8x_cm=100*equilibrium_depth(v*1.8)) for v,a,b in observed]
    # The 6 h primary sample: 0.5 cm sliced layers, 11±2% local maximum pore fill.
    # At t=0 source gives 0±1%. Thus retained final mass in maximally filled slice
    # is a cross-section mass estimate, NOT total deposition over whole column.
    phi=.42; layer=.005
    mass=RHO_ICE*phi*layer*.11; energy=mass*LS
    return dict(note='Hudson 2009 Table 1 conditional equilibrium threshold; not a fit to transient deposition',Tsurface_K=268,
        nominal_downward_cooling_K_m=1300,P_Pa=600,
        initial_tangent_demo={str(r):initial_frost(r/1000) for r in (1.60,2.88,3.2)},
        if_gradient_connects_268_and_193_over_5cm=initial_frost(.0016,thermal_gradient=1500.),measured_empty_bed_D_250K_586Pa_m2_s=.00047,phi=phi,
        rows=rows,surface_sat_g_m3=rhoice(268)*1e3,obs24h_low_to_high_depth_span_cm=[2.2,0.0],
        mean48h_patterned_low_high_cm=[2.0,.8],mean48h_patterned_uncertainty_cm=[.1,.3],
        selected_six_hour_layer_mass=dict(max_fill=.11,fill_unc=.02,
           kg_m2=mass,kg_m2_unc_fill_only=RHO_ICE*phi*layer*.02,
           phase_energy_if_all_deposited_J_m2=energy,
           equivalent_mean_latent_W_m2=energy/(6*3600),empty_pore_vapour_at_1p6_g_m3_kg_m2=.0016*phi*layer,
           standard_initial_zero_filling_unc=.01,layer_m=layer),
        high_target_g_m3=1.6,observed_max_fill_after530h_pct=90,unc_pct=4)

def sensitivity_flux(rows):
    """Use published density difference directly, reconstruct upper vapor density
    for a finite-concentration sensitivity, NOT a refit on the pressure holdout.
    Mean-c proxy and constant-total-P Stefan are alternative diagnostics, not
    multiplicative corrections or otherwise fits to measured J.
    """
    out=[]
    for q in rows:
        L,P,T,Ta,delta,J,c=[float(q[k]) for k in ('thickness_m','P_Pa','Tice_K','Tair_K','delta_rho_kg_m3','J_kg_m2_s','mean_c')]
        rho_air=rhoice(T)-delta
        yi=pice(T)/P; ya=rho_air*RV*Ta/P
        if not (0<=ya<yi<1): continue
        out.append(dict(id=q['run_id'],g=q['group'],P=P,L=L,measured_required_latent_W_m2=J*LS,
                        xice=yi,xair=ya,r_stefan=concentration_factor(yi,ya),
                        r_mass=1/(1-c),
                        rho0_Tair_over_true=rhoice(Ta)/rhoice(T),
                        delta_rho_if_Tair_front_over_true=(rhoice(Ta)-rho_air)/delta))
    return out

def lab_summary(f):
    with open(f, newline='') as s: inp=[q for q in csv.DictReader(s) if q['gas']=='CO2']
    rows=sensitivity_flux(inp)
    groups=sorted(set(q['g'] for q in rows))
    def desc(vals):return dict(lo=min(vals),median=median(vals),hi=max(vals))
    grouped={}
    for g in groups:
        a=[q for q in rows if q['g']==g]
        grouped[g]=dict(n=len(a),P_Pa=desc([q['P'] for q in a]),
         latent_W_m2=desc([q['measured_required_latent_W_m2'] for q in a]),
         paper_mean_c_advection_factor=desc([q['r_mass'] for q in a]),
         isothermal_stefan_factor=desc([q['r_stefan'] for q in a]),
         delta_rho_if_air_subst_for_ice=desc([q['delta_rho_if_Tair_front_over_true'] for q in a]),
         max_inferred_x_ice=max(q['xice'] for q in a))
    return dict(note='source delta-rho rounded, separate diagnostics not exact advection corrections, Tair substitution deliberately incorrect',usable=len(rows),considered=len(inp),excluded=[r['run_id'] for r in inp if r['run_id'] not in {q['id'] for q in rows}],groups=grouped)

def main(path=None):
    v={'same_D_geometry':cap_identification(),'dry_step':transient_outputs(),'retreat':geometry_output(),
       'closed':{'sublimation':closed_cell(),'finite_donor':closed_cell(ice0=.0001),
                 'deposition':closed_cell(ice0=.0005,v0=.001,t0=235),
                 'saturated':closed_cell(ice0=.0005,v0=rhoice(245),t0=245)},
       'inward_primary':frost_output()}
    if path: v['laboratory_gradients']=lab_summary(path)
    return v
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--observations',type=Path); ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    res=json.dumps(main(args.observations),indent=2,sort_keys=True,allow_nan=False)+'\n'
    if args.output:args.output.write_text(res)
    else:print(res,end='')
