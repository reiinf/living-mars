#!/usr/bin/env python3
"""Independent Q332 analytic tests; no Mars integration and no fitted parameters."""
import math,hashlib
from pathlib import Path
assert hashlib.sha256(Path(__file__).with_name('PROTOCOL.md').read_bytes()).hexdigest()=='16099306e02b897e005dac9ff2f820ee43f18c2539b2a6c3a58dde21d736a488'
import ledger as L
def close(x,y,a=1e-8,r=1e-10):assert math.isclose(x,y,abs_tol=a,rel_tol=r),(x,y)
def throws(f):
 try: f()
 except (ValueError,TypeError):return
 raise AssertionError('expected fail-closed')
def energy(*v):return math.fsum(x.energy_j for x in v)
def mass(*v):return math.fsum(sum(x.mass_by_species_kg.values()) for x in v)
# 1. Unequal area sensible passive contact, independent implicit algebra.
a=L.Source.at(2,10000,1000,250);b=L.Surface.at(1,2000,0,250)
x,y,q=L.contact(a,b,conductance_w_m2_k=10,area_m2=1,dt_s=100)
K=10*1*100;Cs=2*1000;Cr=2000;T1=260;T2=250
analytic=K*(T1-T2)/(1+K*(1/Cs+1/Cr))
close(q,analytic);close(x.temp_k,T1-q/Cs);close(y.temp_k,T2+q/Cr);close(energy(x,y),energy(a,b))
assert x.temp_k>=y.temp_k and a.energy_j==20000 and b.temp_k==250
assert a.energy_j/2-x.energy_j/2==q/2 and y.energy_j-b.energy_j==q
print('unequal-area implicit',q,x.temp_k,y.temp_k)
# Same passive sensible equation in continuous time; backward-Euler is not exact.
Q_cont=10000*(-math.expm1(-1))
assert Q_cont>analytic
a_sub,b_sub=a,b
q_sub=0.
for _ in range(10):
 a_sub,b_sub,dq=L.contact(a_sub,b_sub,conductance_w_m2_k=10,area_m2=1,dt_s=10)
 q_sub+=dq
close(q_sub,10000*(1-1.1**-10));close(energy(a_sub,b_sub),energy(a,b))
assert analytic<q_sub<Q_cont
print('100s BE / 10 x 10s BE / continuous J',analytic,q_sub,Q_cont)
# Scaling amounts/areas multiplies exact Q but not T.
a2=L.Source.at(6,10000,1000,250);b2=L.Surface.at(3,2000,0,250)
x2,y2,q2=L.contact(a2,b2,conductance_w_m2_k=10,area_m2=3,dt_s=100)
close(q2,3*q);close(x2.temp_k,x.temp_k);close(y2.temp_k,y.temp_k)
# Reverse order must give signed same amount.
u,v,qrev=L.contact(b,a,conductance_w_m2_k=10,area_m2=1,dt_s=100)
close(qrev,-q);close(u.temp_k,y.temp_k);close(v.temp_k,x.temp_k)
# Tiny hot bank; explicit source floor and repeated no-op.
a=L.Source.at(1,100,1000,295);b=L.Surface.at(1,2000,0,250)
x,y,q=L.contact(a,b,conductance_w_m2_k=10,area_m2=1,dt_s=1000)
assert x.energy_j==0;close(q,100);close(y.temp_k,250+100/2000);close(energy(a,b),energy(x,y))
assert L.contact(x,y,conductance_w_m2_k=10,area_m2=1,dt_s=1000)==(x,y,0.)
# No reverse charging when source is cold
a=L.Source.at(1,100,1000,250);b=L.Surface.at(1,2000,0,280)
assert L.contact(a,b,conductance_w_m2_k=1,area_m2=1,dt_s=100)==(a,b,0.)
print('finite donor exhausted',q)
# 2. Latent plateau, exact Q converted once, independent conduction analytic while plateau stays fixed.
a=L.Source.at(1,10_000_000,1_000_000,273.15);b=L.Surface.at(1,1000,1,273.15,liquid_fraction=0)
x,y,q=L.contact(a,b,conductance_w_m2_k=100,area_m2=1,dt_s=100)
want=10000*10/(1+10000/1_000_000)
close(q,want);close(y.temp_k,273.15);close(y.liquid_kg,q/334000);close(y.liquid_kg+y.ice_kg,1)
close(energy(a,b),energy(x,y),a=2e-8)
# external exact cooling re-freezes same energy, not extra
z,bound=L.boundary(y,flux_w_m2=-q/100,area_m2=1,dt_s=100)
close(bound,-q);close(z.liquid_kg,0);close(z.ice_kg,1);close(z.temp_k,273.15)
# Cross whole plateau then sensible liquid with exact accounting
z,bound=L.boundary(b,flux_w_m2=(334000+(1000+4200)*5)/100,area_m2=1,dt_s=100)
close(z.temp_k,278.15);close(z.liquid_kg,1);close(z.energy_j-b.energy_j,bound)
print('latent transfer J liquid',q,y.liquid_kg,'crossed plateau liquid',z.liquid_kg)
# 3. Constant Cp Ar mass port gauge. Previous energy arbitrary reference can be positive or negative.
cp=20.786/.039948
for ref in (200,300):
 g=L.Gas.at(2,{'ar':5},290,ref_k=ref)
 n,h=L.gas_port(g,'ar',4,inlet_k=280)
 close(n.mass_by_species_kg['ar'],14);close(n.temp_k,(10*290+4*280)/14)
 close(h,4*cp*(280-ref));close(n.energy_j-g.energy_j,h)
 if ref==300: assert h<0
 d,hout=L.gas_port(n,'ar',-3)
 close(d.temp_k,n.temp_k);close(hout,-3*cp*(n.temp_k-ref))
 print('gauge',ref,'h_in J',h,'mix T',n.temp_k,'out',hout)
# Common-reference internal mass/enthalpy, unequal areas, negative transported reference H accepted.
g=L.Gas.at(2,{'ar':5},240,ref_k=273.15);r=L.Gas.at(3,{'ar':2},290,ref_k=273.15)
d,n,h=L.gas_transfer(g,r,'ar',4)
close(mass(g,r),mass(d,n));close(d.mass_by_species_kg['ar'],6);close(n.mass_by_species_kg['ar'],10)
close(d.temp_k,240);close(n.temp_k,(6*290+4*240)/10);close(h,4*cp*(240-273.15));assert h<0
close(energy(g,r),energy(d,n))
# Nonzero species composition: selective transfer leaves donor uniform T; receiver mixes analytically
g=L.Gas.at(1,{'ar':3,'n2':4},260,ref_k=200);r=L.Gas.at(1,{'ar':1,'co2':2},280,ref_k=200)
d,n,h=L.gas_transfer(g,r,'ar',1)
close(d.temp_k,260);assert d.mass_by_species_kg['n2']==4 and n.mass_by_species_kg['co2']==2
assert 260<n.temp_k<280
close(energy(g,r),energy(d,n));close(mass(g,r),mass(d,n))
# Temperature-changing passive gas/surface contact Cp constant, area explicit.
g=L.Gas.at(2,{'ar':5},290,ref_k=200);s=L.Surface.at(1,1000,0,270)
g2,s2,q=L.contact(g,s,conductance_w_m2_k=5,area_m2=1,dt_s=100)
want=500*20/(1+500*(1/(10*cp)+1/1000))
close(q,want);close(g2.temp_k,290-q/(10*cp));close(s2.temp_k,270+q/1000);close(energy(g,s),energy(g2,s2))
# 4. Signed external flux W/m²×declared footprint area m²×time s.
g=L.Gas.at(4,{'ar':2},250,ref_k=200)
u,q=L.boundary(g,flux_w_m2=100,area_m2=1.5,dt_s=40)
close(q,6000);close(u.temp_k,250+q/(8*cp));v,q=L.boundary(u,flux_w_m2=-100,area_m2=1.5,dt_s=40)
close(q,-6000);close(v.temp_k,g.temp_k);close(v.energy_j,g.energy_j)
# 5. Failure and original values unchanged.
initial=(g,s)
for f in (
 lambda:L.contact(g,s,conductance_w_m2_k=1,area_m2=2,dt_s=10), # s area 1
 lambda:L.contact(g,s,conductance_w_m2_k=-1,area_m2=1,dt_s=10),
 lambda:L.contact(g,s,conductance_w_m2_k=1,area_m2=1,dt_s=-10),
 lambda:L.contact(g,g,conductance_w_m2_k=1,area_m2=1,dt_s=10),
 lambda:L.boundary(g,flux_w_m2=float('nan'),area_m2=1,dt_s=40),
 lambda:L.boundary(g,flux_w_m2=1e10,area_m2=1,dt_s=40),
 lambda:L.boundary(g,flux_w_m2=-1e10,area_m2=1,dt_s=40),
 lambda:L.Gas.at(0,{'ar':1},250),
 lambda:L.Gas.at(1,{'other':1},250),
 lambda:L.Gas.at(1,{'ar':0},250),
 lambda:L.Gas.at(1,{'ar':-1},250),
 lambda:L.Gas.at(1,{'ar':1},301),
 lambda:L.gas_port(g,'ar',-100),
 lambda:L.gas_port(g,'ar',-8), # exact full-vacuum unsupported
 lambda:L.gas_port(g,'ar',1),
 lambda:L.gas_port(g,'ar',-1,inlet_k=250),
 lambda:L.gas_transfer(g,L.Gas.at(1,{'ar':1},250,ref_k=250),'ar',1),
 lambda:L.Surface.at(1,1000,1,272,liquid_fraction=1),
 lambda:L.Surface.at(1,1000,1,273.15), # plateau requires state
 lambda:L.Source.at(1,-1,1000,250),
):
 throws(f)
assert initial==(g,s) and g.temp_k==250
# Regression for exact endpoint states: ideal isothermal mass ports remain inside declared caloric range.
endpoint=[]
for ref in (200,250,273.15,300):
 for T in (200,300):
  for sp in ('ar','co2','n2','co','o2'):
   g=L.Gas.at(1.7,{sp:2.1,'ar':.4} if sp!='ar' else {'ar':2.1},T,ref_k=ref)
   try:
    n,q=L.gas_port(g,sp,.13,inlet_k=T)
    close(n.temp_k,T)
    b,out=L.gas_port(n,sp,-.13)
    close(b.temp_k,T);close(b.energy_j,g.energy_j)
   except ValueError as e: endpoint.append((ref,T,sp,str(e)))
assert len(endpoint)==0,endpoint
print('all 40 valid endpoint ports passed')
print('all main independent analytic cases passed')
