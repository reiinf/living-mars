import json,numpy as np
from model import *
def case(n,amp=.03,heat=False,work=True):
    L=1e6;p=Params(L/n);x=(np.arange(n)+.5)*p.dx
    s0=636/p.g; T0=210.
    U=state(np.full(n,s0),0.,T0*(1+amp*np.cos(2*np.pi*x/L)),p)
    q=lambda t: 40*np.cos(2*np.pi*x/L) + 10.
    V,stats=integrate(U,p,1800.,q if heat else None,work)
    b,z=ledger(U,p),ledger(V,p)
    stats.update(wind_max=float(np.max(np.abs(variables(V,p)[1]))),Tmin=float(variables(V,p)[2].min()),Tmax=float(variables(V,p)[2].max()),delta_mass=float(z[0]-b[0]),delta_momentum=float(z[1]-b[1]),delta_thermal_J_per_m=float((z[2:4]-b[2:4]).sum()),delta_kinetic_J_per_m=float(z[4]-b[4]),relative_energy_residual=float(((z[2:]-b[2:]).sum()-stats['heat_J_per_m'])/b[2:].sum()))
    return stats
if __name__=="__main__":
 print(json.dumps(dict(gamma=Params(1).gamma,isothermal_speed_m_s=np.sqrt(188.9*210),adiabatic_column_mode_m_s=np.sqrt(Params(1).gamma*188.9*210),uniform=case(128,0),thermal_gradient=case(128),heated=case(128,0,True),no_pressure_work=case(128,work=False)),indent=2))
