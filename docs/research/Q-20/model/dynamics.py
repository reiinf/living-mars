"""Finite-inventory and heat experiments; SI on a 1 m² patch, illustrative not Mars."""
from pathlib import Path
from math import pi, exp
import json
from ice_front import Column,L_SUB,RHO_ICE,steady_flux,quasi_step,p_to_rho,ps_ice

def harmonic_exact(t,L,phi,D,s):
    """Cumulative transport at both ends of a 1D slab initially dry, Dirichlet ends."""
    time=phi*L*L/D; fo=t/time; j=D*s/L
    top=sum((-1)**k*exp(-k*k*pi*pi*fo)/(k*k) for k in range(1,151))
    bot=sum(exp(-k*k*pi*pi*fo)/(k*k) for k in range(1,151))
    return dict(front_kg_m2=j*(t+time/3-2*time*bot/pi**2),upper_kg_m2=j*(t-time/6-2*time*top/pi**2),
                steady_J_kg_m2_s=j,lag_s=time/6,Fo=fo)
def slab(n,steps,t=.4):
    T=220.;s=p_to_rho(ps_ice(T),T)
    c=Column(.05,.2,.05,.4,.0004,T,[0.]*n,None,0.)
    a=harmonic_exact(t,c.L,c.phi,c.D,s)
    for _ in range(steps):c.step(t/steps)
    return dict(cells=n,steps=steps,t_s=t,front_kg_m2=c.positive,upper_kg_m2=c.out,pore_kg_m2=c.vapor_in_pores(),
                front_relative_error=c.positive/a['front_kg_m2']-1,upper_relative_error=c.out/a['upper_kg_m2']-1,
                mass_residual_kg_m2=c.inventory()-.05,heat_residual_J_m2=c.heat-L_SUB*(c.out+c.vapor_in_pores()),oracle=a)
def examples():
    # Receiver vs imposed infinitely replenished chamber under identical T, initially dry pore+head.
    T=220.;rho_s=p_to_rho(ps_ice(T),T);t=3600.;dt=5.;n=round(t/dt)
    xs={}
    for H,label,heat,init in [(None,'open_thermostat',float('inf'),0.),(1.,'finite_1m_receiver',float('inf'),0.),
                   (None,'zero_heat_dry',0.,0.),(None,'zero_heat_old_pore_gas',0.,.6*rho_s),(None,'limited_1mW_m2',.001*dt,0.)]:
        c=Column(.05,.2,.05,.4,.0004,T,[init]*24,H,0.)
        m0=c.inventory()
        for _ in range(n):c.step(dt,heat_in=heat)
        xs[label]=dict(T_K=T,time_s=t,ice_kg_m2=c.m,pore_kg_m2=c.vapor_in_pores(),finite_receiver_kg_m2=c.vapor_in_air(),
           prescribed_boundary_net_out_kg_m2=c.out,subl_kg_m2=c.positive,depos_kg_m2=c.deposited,
           imposed_thermostat_latent_J_m2=c.heat,mass_residual_kg_m2=c.inventory()-m0,
           latent_residual_J_m2=c.heat-L_SUB*(.05-c.m))
    # Pure slab beneath an immobile or following screen vs pore-ice recession with dry matrix behind it.
    # Initial stock and kinetics identical. Illustrative supports, not claims about VIII or laboratory packing.
    base=.05;stock=2.;D=.0004;D_free=.00264;g=rho_s;time=86400.*14
    def run(bulk,mat_D):
        # If loss creates a free gap, R(m)=L/D+m/(rho_ice D_free), not a new dry-regolith layer.
        # Map to equivalent moving R: L_equiv_new=D_base*m/(rho_ice*D_free).
        # The analytic helper bounds bulk frozen density by pure ice. Gas gap has larger equivalent density,
        # so evaluate resistance in gap coordinates with a fixed screen in series.
        if bulk is None:
            v=quasi_step(g,time,ice=stock,capacity=stock,L=base,D=D,heat_in=float('inf'))
            return dict(lost_kg_m2=v[0],remaining_kg_m2=v[1],dry_regolith_m=base,free_gap_m=0.,latent_J_m2=v[3])
        if mat_D==D:
            v=quasi_step(g,time,ice=stock,capacity=stock,L=base,D=D,rho_frozen_bulk=bulk)
            return dict(lost_kg_m2=v[0],remaining_kg_m2=v[1],dry_regolith_m=v[2],free_gap_m=0.,latent_J_m2=v[3])
        v=quasi_step(g,time,ice=stock,capacity=stock,L=0.,D=mat_D,r_ext=base/D,rho_frozen_bulk=bulk)
        return dict(lost_kg_m2=v[0],remaining_kg_m2=v[1],dry_regolith_m=base,free_gap_m=v[2],latent_J_m2=v[3])
    return dict(domain='isothermal dry-pore trace-vapor controls; imposed boundary conditions; not current Mars',
                cover_m=.05,phi=.4,D_bulk_m2_s=.0004,initial_ice_kg_m2=.05,upper_test_time_s=t,
                finite_receiver_equilibrium_water_kg_m2=(1+.05*.4)*rho_s,
                boundary_cases=xs,analytic_grid_refinement=[slab(n,s) for n,s in [(8,16),(16,64),(32,256)]],
                retreat_geometry_test=dict(T_K=T,time_s=time,initial_ice_kg_m2=stock,initial_mantle_m=base,
                   free_gas_D_m2_s=D_free,bed_D_m2_s=D,pore_ice_water_per_bulk_m3=300.,
                   following_screen=run(None,D),fixed_screen_opening_separate_gap=run(RHO_ICE,D_free),
                   initially_ice_cemented_regolith=run(300.,D)))
if __name__=='__main__':print(json.dumps(examples(),indent=2,allow_nan=False))
