from test import *
p=Parameters(Tmin=155,Tmax=310)
# Same old Q47 mixed-zero gauge input, with frozen phase exactly as previous
# high-order counterexample; Q49 active option separately in test.py.
m=Mesh(2);x,y,z=m.xyz.T;s=2200*(1+.003*x);T=285+.15*y;w=s*(.10+.01*x);v=thermo.th.sat_v(T,s,w,p,'liquid')*.998;v[x>0]=w[x>0];l=w-v;u=12*np.cross([0,0,1.],m.xyz)
q=state(s,T,w,v,l,m,p,u);pg=replace(p,href=2312345.67);qg=q.copy();qg[:,4]+=pg.href*w
r,a=run(q,m,p,600,dtmax=100,active=False);rg,b=run(qg,m,pg,600,dtmax=100,active=False);rg[:,4]-=pg.href*rg[:,5]
record(dict(test='warm_zero_gauge_matched_frozen',max_component_relative=float(np.max(abs(r-rg)/np.maximum(1.,abs(r)))),maxT=float(np.max(abs(quantities(r,p)[2]-quantities(rg,p)[2]))),max_wind=float(np.max(np.linalg.norm(quantities(r,p)[1]-quantities(rg,p)[1],axis=1))),max_W=float(np.max(abs(r[:,5]-rg[:,5]))),max_E=float(np.max(abs(r[:,4]-rg[:,4]))),steps=[a['steps'],b['steps']]))
# Finite explicit heat pulse with sufficiently rich condensed stock to retain
# liquid after genuine cold -> triple -> warm crossing on actual sphere.
m=Mesh(1);T0=272.9;s=4300.;v0=float(thermo.th.sat_v(T0,s,250.,p,'ice'));w=v0+20.
q=stable(m,p,T0,s,w);visited=np.zeros(m.n,bool);heat=lambda t:np.full(m.n,300.);A=m.area/m.area.sum()
def history(**r):
 q=r['final'];s,u,T,P,w,v,d,i,C,R,l=quantities(q,p);visited[:] |= (T==thermo.TM)&(i>1e-8)&(l>1e-8)
for sec in (30000,45000):
 visited[:]=False
 r,log=run(q,m,p,sec,heat=heat,dtmax=120,on_flux=history)
 s,u,T,P,w,v,d,i,C,R,l=quantities(r,p)
 record(dict(test='rich_finite_heat_partial_melt' if sec==30000 else 'rich_finite_heat_full_melt',seconds=sec,initial=diagnostic(q,m,p),final=diagnostic(r,m,p),visited_mixed_triple=int(visited.sum()),initial_cold_final_warm_liquid=int(np.count_nonzero((quantities(q,p)[2]<thermo.TM)&(T>thermo.TM)&(l>0))),imposed_heat_J_m2=300*sec,ledger=log))
