"""Small integration compatibility smoke with Q41 entropy dry core, not a long validation."""
from run import *
path=Path(__file__).resolve().parents[1]/'entropy'/'entropy_core.py'
api=load(path);m=api.Mesh(1,R);p=api.Parameters();z=np.zeros(m.n)
q=init(api,m,p,20.);s,u,t,_=api.vars(q,p);x=m.xyz[:,0];y=m.xyz[:,1]
q=api.state(s*(1+.01*x),t+.5*y,m,p,u)
h=(x>.13).astype(float);rat=np.stack((.001*h,.001*(1-h),np.full(m.n,.999)))
for high in (False,True):
 L=Ledger(m,q[:,0],rat,'fct');out,info=api.run(q,z,m,p,3600.,on_step=L.callback,high_order=high)
 base,_=api.run(q,z,m,p,3600.,high_order=high)
 err=float(np.max(abs(L.X[:2].sum(axis=0)/L.mass-.001)))
 assert np.array_equal(out,base), 'passive callback altered dry trajectory'
 assert err<1e-10 and L.X.min()>=0 and L.stats['inventory_relative_residual']<1e-10
 print(json.dumps(dict(core_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),high_order=high,cells=m.n,seconds=3600.,steps=info['steps'],dry_bitwise_equal=True,total_water_uniform_error=err,transport=L.summary()),allow_nan=False),flush=True)
