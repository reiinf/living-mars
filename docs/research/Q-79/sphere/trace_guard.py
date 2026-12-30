"""Deterministic stress of reconstructed frozen trace saturation gate.
All donors/stencils undersaturated gas; nonlinear trace may supersaturate.
"""
from test import *
m,z,dry,_,_,_=setup(2);rng=np.random.default_rng(20261230);rec=Reconstruction(m);zc=z-z.min();found=None
for it in range(32):
 T=205+58*rng.random(m.n);ratio=.5+.498*rng.random(m.n);pv=thermo.psat(T,'ice')*ratio;V=pv*p.R*dry/(p.Rv*p.g*dry-pv*(p.Rv-p.R));u=3*rng.normal(size=(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz;q=state(dry,T,V,V,0,m,p,z,u);qc=q.copy();qc[:,4]-=p.g*z.min()*qc[:,0]
 _,_,co=rec.correction(qc,p,zc);assert np.all(co['stencil_weight']==1.)
 if co['trace_zero_edges']>0:
  found=(it,q,co);break
if found is None:
 emit(dict(test='trace_gate_stress',status='no trace cut found in 32 controlled fields'));raise SystemExit
it,q,co=found;_,out=runner('trace_gate_actual_stage',q,m,p,z,1.,high=True);out.update(seed=20261230,case=it,direct_trace_zero_edges=co['trace_zero_edges'],direct_invalid_faces=co['invalid_faces'],direct_stencil_zero_edges=co['stencil_zero_edges'],direct_min_trace_weight=float(min(co['trace_weight_left'].min(),co['trace_weight_right'].min())));assert out['ledger']['high_trace_zero_edges']>0 and out['audit']['zero_edge_nonlow']==0;emit(out)
