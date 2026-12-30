"""Conservative wet-head reachability and mixed reservoir/raster runoff.
Only a Q48 conditional closure; no IX, precipitation or observed runoff.
"""
import numpy as np, math,time,copy,importlib.util,sys
from pathlib import Path
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
q48=load('q52_q48',HERE.parent/'Q-48/runoff/model.py')
geo=load('q52_q46',HERE.parent/'Q-46/watershed/model.py')
G=q48.G;RHO=q48.RHO

class Curve:
    """Continuous monotone hypsometry, exact piecewise linear V(H).
    z referenced to the same Grid datum, areas are finite physical m²."""
    def __init__(self,z,a):
        z=np.asarray(z,float).ravel();a=np.asarray(a,float).ravel()
        if z.size==0 or a.shape!=z.shape or not np.all(np.isfinite(z)&np.isfinite(a)&(a>0)):raise ValueError('curve')
        order=np.argsort(z,kind='stable');z=z[order];a=a[order]
        # Coalesce plateaus so breakpoints strictly increase.
        zz,first=np.unique(z,return_index=True);aa=np.add.reduceat(a,first)
        A=np.cumsum(aa);d=np.diff(zz)
        breakV=np.r_[0.,np.cumsum(A[:-1]*d)]
        breakE=np.r_[0.,np.cumsum((zz[:-1]+zz[1:])*.5*np.diff(breakV))]
        self.z=zz;self.A=A;self.V=breakV;self.E=breakE
    def level(self,v):
        if not math.isfinite(v) or v<0:raise ValueError('volume')
        k=int(np.searchsorted(self.V,v,side='right')-1)
        return float(self.z[k]+(v-self.V[k])/self.A[k])
    def volume(self,h):
        if not math.isfinite(h):raise ValueError('head')
        k=int(np.searchsorted(self.z,h,side='right')-1)
        return 0. if k<0 else float(self.V[k]+self.A[k]*(h-self.z[k]))
    def energy(self,v):
        k=int(np.searchsorted(self.V,v,side='right')-1);x=v-self.V[k]
        return float(self.E[k]+x*self.z[k]+.5*x*x/self.A[k])

class Connectivity:
    """Cardinal connected components of every strict sublevel of a pool mask.
    Guard every crossed stage, so instant leveling cannot bypass an internal
    saddle or connect diagonal-only islands.  Equal heights activated together.
    """
    def __init__(self,g,mask):
        indices=np.flatnonzero(mask);order=indices[np.argsort(g.z[indices],kind='stable')]
        levels,starts=np.unique(g.z[order],return_index=True);ends=np.r_[starts[1:],len(order)]
        parent=np.full(len(mask),-1,np.int32);size=np.zeros(len(mask),np.int32)
        h,w=g.shape;count=0;counts=[]
        def root(i):
            while parent[i]!=i:
                parent[i]=parent[parent[i]];i=int(parent[i])
            return i
        for start,end in zip(starts,ends):
            for i in order[start:end]:parent[i]=i;size[i]=1;count+=1
            for i in order[start:end]:
                y,x=divmod(int(i),w)
                for dy,dx in ((-1,0),(1,0),(0,-1),(0,1)):
                    yy,xx=y+dy,x+dx
                    if 0<=yy<h and 0<=xx<w:
                        j=yy*w+xx
                        if parent[j]>=0:
                            a,b=root(int(i)),root(j)
                            if a!=b:
                                if size[a]<size[b]:a,b=b,a
                                parent[b]=a;size[a]+=size[b];count-=1
            counts.append(count)
        self.z=levels;self.components=np.asarray(counts,np.int32)
        self.bad_prefix=np.r_[0,np.cumsum(self.components!=1,dtype=np.int32)]
    def _index(self,H):
        # z==H is dry. If empty, validate the minimum plateau for potential wetting.
        return max(0,int(np.searchsorted(self.z,H,side='left')-1))
    def check(self,H0,H1):
        a,b=sorted((self._index(H0),self._index(H1)))
        if self.bad_prefix[b+1]!=self.bad_prefix[a]:raise ValueError('pool cardinal sublevel disconnected; use detailed raster')

def maxwet(g,v):
    x=np.asarray(v,float).ravel();w=x>0
    return float(np.max(g.z[w]+x[w]/g.area[w])) if np.any(w) else -math.inf

def prune(g,v,margin=1e-8):
    """Wet-head maximum principle: no positive transfer to beds above max
    INITIAL wet head in Q48 closed/no-source model. Keep margin for FP."""
    if margin<0 or not math.isfinite(margin):raise ValueError('margin')
    H=maxwet(g,v);new=copy.copy(g);new.colors=[]
    for a,b,d,w in g.colors:
        good=np.maximum(g.z[a],g.z[b])<=H+margin
        new.colors.append(tuple(x[good] for x in (a,b,d,w)))
    return new,dict(initial_max_wet_head_m=H if math.isfinite(H) else None,total_faces=sum(len(c[0]) for c in g.colors),remaining_faces=sum(len(c[0]) for c in new.colors),margin_m=margin)

class Hybrid:
    """Each mask instant-equalizes *within* its storage curve, outside remains
    Q48 explicit cell volumes and same paired friction. Distinct pool masks
    may exchange by actual adjacent face, not distant/diagonal spill graph.
    Assumption shortcuts interior hydraulics; compare against Q48 raster."""
    def __init__(self,g,masks,v,*,mobile=True):
        self.g=g;self.v=np.asarray(v,float).ravel().copy()
        if self.v.shape!=g.area.shape or not np.all(np.isfinite(self.v)&(self.v>=0)) or np.any(self.v[~g.valid.ravel()]!=0):raise ValueError('initial finite volume')
        self.mobile=bool(mobile);self.poolmap=np.full(len(self.v),-1,np.int32);self.curves=[];self.connectivity=[];V=[]
        for i,m in enumerate(masks):
            m=np.asarray(m,bool).ravel()
            if m.shape!=self.v.shape or not m.any() or np.any(m&(self.poolmap>=0)) or np.any(m&~g.valid.ravel()):raise ValueError('pool mask')
            self.poolmap[m]=i;curve=Curve(g.z[m],g.area[m]);pool=float(self.v[m].sum());self.curves.append(curve);conn=Connectivity(g,m);self.connectivity.append(conn);V.append(pool)
            h=curve.level(pool);conn.check(h,h)
            # Refuse nonhydrostatic initial redistribution: otherwise model silently teleports water.
            expect=np.maximum(0.,h-g.z[m])*g.area[m]
            if not np.allclose(expect,self.v[m],rtol=1e-12,atol=1e-8) or np.sum(np.abs(expect-self.v[m]))>1e-10*max(1.,pool):raise ValueError('initial pool not hydrostatic')
            self.v[m]=0.
        self.pool=np.asarray(V,float)
        self.colors=[];self.edges=[]
        # No precipitation/melt or external head here; initial-H bound is valid.
        exactv=self.field();threshold=maxwet(g,exactv)+1e-8
        self.n_initial_faces=sum(len(c[0]) for c in g.colors)
        for a,b,d,w in g.colors:
            pm,qm=self.poolmap[a],self.poolmap[b]
            keep=np.maximum(g.z[a],g.z[b])<=threshold
            native=(pm<0)&(qm<0)&keep;self.colors.append(tuple(x[native] for x in (a,b,d,w)))
            ext=(pm!=qm)&((pm>=0)|(qm>=0))&keep
            self.edges.append([(int(i),int(j),float(dx),float(B)) for i,j,dx,B in zip(a[ext],b[ext],d[ext],w[ext])])
        self.n_receiver_faces=sum(len(x[0]) for x in self.colors);self.n_pool_faces=sum(map(len,self.edges))
    def field(self):
        v=self.v.copy()
        for i,c in enumerate(self.curves):
            m=self.poolmap==i;v[m]=np.maximum(0.,c.level(float(self.pool[i]))-self.g.z[m])*self.g.area[m]
        return v
    def stock(self):
        return float(self.v.sum()+self.pool.sum())
    def energy(self):
        return q48.state_energy(self.g,self.v)+sum(c.energy(float(v)) for c,v in zip(self.curves,self.pool))
    def node(self,i):
        p=int(self.poolmap[i])
        if p>=0:
            stock=float(self.pool[p]);c=self.curves[p]
            return stock,c.level,c.volume,lambda a:self.pool.__setitem__(p,a),c.energy
        z=float(self.g.z[i]);A=float(self.g.area[i]);stock=float(self.v[i])
        return stock,lambda x:z+x/A,lambda H:max(0.,H-z)*A,lambda a:self.v.__setitem__(i,a),lambda x:z*x+.5*x*x/A
    def guard_change(self,i,old,new):
        k=int(self.poolmap[i])
        if k>=0:self.connectivity[k].check(self.curves[k].level(old),self.curves[k].level(new))
    def pair(self,a,b,d,B,dt,p):
        na,nb=self.node(a),self.node(b)
        za,zb=float(self.g.z[a]),float(self.g.z[b]);Ha=max(za,na[1](na[0]));Hb=max(zb,nb[1](nb[0]))
        if Ha==Hb:return 0.,0.,0.,0.
        if Hb>Ha:na,nb=nb,na;za,zb=zb,za;Ha,Hb=Hb,Ha;a,b=b,a
        s,lev,volume,set_s,energy_s=na;r,dlev,dvolume,set_r,energy_r=nb;sill=max(za,zb)
        if Ha<=sill or s<=0:return 0.,0.,0.,0.
        upper=min(s,max(0.,s-volume(sill)))
        def flux(x):
            Hs=max(za,lev(s-x));Ht=max(zb,dlev(r+x));h=max(0.,Hs-sill);S=max(0.,(Hs-Ht)/d)
            return B*h*float(q48.speed(h,S,p))
        q0=flux(0.);upper=min(upper,dt*q0)
        if upper<=0:return 0.,0.,0.,0.
        # monotone q(x) and no reverse-head; bracket at exact overtop/stock or q0*dt.
        x=brentq(lambda x:x-dt*flux(x),0.,upper,xtol=1e-14)
        # Match Q48's actual debit and avoid a round-up through root. Keep volume ledger.
        qu=max(math.ulp(s),math.ulp(r+x));x=math.floor(x/qu)*qu
        news=s-x;debit=s-news;newr=r+debit
        if debit<0 or debit>upper or lev(news)<max(sill,dlev(newr),zb)-1e-9:return 0.,0.,0.,0.
        # Exact signed PE loss of two hypsometries; scalar cancellation bounded.
        D=energy_s(s)+energy_r(r)-energy_s(news)-energy_r(newr)
        if D< -1e-9*max(1.,abs(energy_s(s)),abs(energy_r(r))):raise AssertionError('PE increase')
        self.guard_change(a,s,news);self.guard_change(b,r,newr)
        # Receiving a dry perched interface must not teleport water to a
        # lower pool across an unrepresented dry internal ridge. Require
        # recipient contact be in the actual final connected wet sublevel.
        if debit>0 and self.poolmap[b]>=0 and dlev(newr)<=zb:raise ValueError('pool receiving contact not wet; use detailed raster')
        set_s(news);set_r(newr)
        h=Ha-sill;u=float(q48.speed(h,(Ha-Hb)/d,p));return debit,max(0.,D),u/math.sqrt(p.g*h),u*h/p.nu

    def evolve(self,duration,dt,p=q48.Friction(),record=6,mask=None,sinks=()):
        if not math.isfinite(dt) or dt<=0 or not math.isfinite(duration) or duration<0:raise ValueError('time')
        g=self.g;stock0=self.stock();E0=self.energy();clock=time.perf_counter();t=0.;step=0;D=0.;gross=0.;rows=[];mxFr=0.;mxRe=0.;removed=0.;sink_book=[]
        # Explicit finite contact area, prescribed rate and capacity, no physical infiltration law.
        for cell,rate,contact,capacity in sinks:
            if type(cell)!=int or not 0<=cell<len(self.v) or not g.valid.ravel()[cell] or not all(math.isfinite(x) and x>=0 for x in (rate,contact,capacity)) or contact>g.area[cell]:raise ValueError('finite sink')
            sink_book.append([cell,rate,contact,capacity,0.])
        if mask is not None:mask=np.asarray(mask,bool).ravel()
        def row():
            v=self.field();return dict(time_s=t,volume_m3=self.stock(),surface_liquid_m3=self.stock() if self.mobile else 0.,immobile_m3=0. if self.mobile else self.stock(),volume_residual_m3=self.stock()+sum(x[4] for x in sink_book)-stock0,sink_m3=sum(x[4] for x in sink_book),removed_PE_J=p.g*RHO*removed,field_vs_book_m3=float(v.sum()-self.stock()),PE_residual_J=p.g*RHO*(self.energy()+D+removed-E0),PE_dissipation_J=p.g*RHO*D,edge_stock_m3=float(v[g.edge].sum()),outside_mask_m3=float(v[~mask].sum()) if mask is not None else None,gross_transport_m3=gross,pool_stock_m3=self.pool.tolist(),pool_level_m=[c.level(float(x))+g.z0 for c,x in zip(self.curves,self.pool)])
        rows.append(row())
        for stop in np.linspace(0,duration,record+1)[1:]:
            while t<stop-1e-12:
                h=min(dt,stop-t)
                if self.mobile:
                    inds=range(4) if step%2==0 else range(3,-1,-1)
                    for i in inds:
                        a=q48.face_step(g,self.v,self.colors[i],h,p);D+=a['D'];gross+=a['move'];mxFr=max(mxFr,a['max_Fr']);mxRe=max(mxRe,a['Re'])
                        edges=self.edges[i] if step%2==0 else self.edges[i][::-1]
                        for edge in edges:
                            x,d,fr,re=self.pair(*edge,h,p);gross+=x;D+=d;mxFr=max(mxFr,fr);mxRe=max(mxRe,re)
                    for sink in sink_book:
                        i,rate,contact,capacity,old=sink;stock,lev,volume,set_v,energy=self.node(i)
                        x=min(max(0.,stock-volume(float(g.z[i]))),rate*contact*h,max(0.,capacity-old))
                        q=max(math.ulp(stock),math.ulp(old+x));x=math.floor(x/q)*q;new=stock-x;actual=stock-new
                        if actual>0:self.guard_change(i,stock,new);set_v(new);sink[4]+=actual;removed+=energy(stock)-energy(new)
                t+=h;step+=1
            rows.append(row())
        return dict(rows=rows,steps=step,seconds=time.perf_counter()-clock,final=self.field().reshape(g.shape),max_Fr=mxFr,max_Re_h=mxRe,receiver_faces=self.n_receiver_faces,pool_faces=self.n_pool_faces,all_faces=self.n_initial_faces,max_volume_residual=max(abs(x['volume_residual_m3']) for x in rows),max_PE_residual_J=max(abs(x['PE_residual_J']) for x in rows))
