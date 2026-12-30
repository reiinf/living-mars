"""Alternative high-order reconstruction, same Q41 local entropy flux limiter.
Reconstruct physical tangent residuals about EACH CELL's local equilibrium,
not scalar geographic velocity across polar coordinate singularities.
The first-order anchor and semidiscrete source/entropy proof are unchanged.
"""
import importlib.util
import sys
from pathlib import Path
import numpy as np
_spec=importlib.util.spec_from_file_location('q41_vector_private',Path(__file__).with_name('entropy_core.py'))
_core=importlib.util.module_from_spec(_spec);sys.modules[_spec.name]=_core;_spec.loader.exec_module(_core)
Mesh,Parameters,state,vars,transport=_core.Mesh,_core.Parameters,_core.state,_core.vars,_core.transport
equilibrium,entropy,axial_density=_core.equilibrium,_core.entropy,_core.axial_density
_Base=_core.Operator

class Operator(_Base):
    def __init__(self,m,high_order=True,quad=8):
        super().__init__(m,high_order,quad)
        # Exact node geometry identical to base quadrature; cache local log-map.
        x,w=np.polynomial.legendre.leggauss(quad)
        a=m.length/(2*m.radius);t=a[:,None]*x
        tau=np.cross(m.mid,m.normal)
        nodes=np.cos(t)[:,:,None]*m.mid[:,None,:]+np.sin(t)[:,:,None]*tau[:,None,:]
        self.nodes=nodes;self.node_k=np.cross([0.,0.,1.],nodes)
        self.node_east=self.node_k/np.linalg.norm(self.node_k,axis=2)[:,:,None]
        self.node_north=np.cross(nodes,self.node_east)
        def localcoords(n,base,basis):
            dot=np.sum(n*base[:,None,None,:],axis=3)
            v=n-dot[:,:,:,None]*base[:,None,None,:]
            sn=np.linalg.norm(v,axis=3)
            return np.einsum('nkgi,nji->nkgj',v,basis)*(np.arctan2(sn,dot)/sn)[:,:,:,None]
        self.nodecoords=localcoords(nodes[self.ed],m.xyz,self.basis)
        self.cell_k=np.cross([0.,0.,1.],m.xyz)
    def _reconstruct(self,s,T,U,V,A,c2,p,limited):
        m=self.m;logt=np.log(T)
        u=U[:,None]*self.cell_k+V[:,None]*self.north
        residual=u-U[:,None]*self.cell_k
        vp=np.einsum('ni,nji->nj',residual,self.basis)
        # Evaluate ALL neighboring values as fluctuations about this cell's
        # own equilibrium reference (U_i,T_i,A_i), then parallel transport
        # the tangent residual to the cell center. No neighbor U/c difference.
        vnb=u[self.nb]-U[:,None,None]*self.cell_k[self.nb]
        vv=transport(vnb.reshape(-1,3),m.xyz[self.nb].reshape(-1,3),np.repeat(m.xyz,3,axis=0)).reshape(m.n,3,3)
        vn=np.einsum('nki,nji->nkj',vv,self.basis)
        ln=np.log(s)
        shifted=ln[self.nb]-A[:,None]*(c2[self.nb]-c2[:,None])
        base=np.column_stack((ln,logt,vp))
        neigh=np.concatenate((shifted[:,:,None],logt[self.nb][:,:,None],vn),axis=2)
        slope=np.einsum('njk,nkd->njd',self.L,neigh-base[:,None,:])
        inc=np.einsum('nkgj,njd->nkgd',self.nodecoords,slope)
        if limited:
            mn=np.minimum(base,neigh.min(axis=1));mx=np.maximum(base,neigh.max(axis=1));eps=1e-14
            ratio=np.where(inc>eps,(mx-base)[:,None,None,:]/np.maximum(inc,eps),
                  np.where(inc< -eps,(mn-base)[:,None,None,:]/np.minimum(inc,-eps),1.))
            inc*=np.clip(ratio.min(axis=(1,2)),0,1)[:,None,None,:]
        l,r=m.l,m.r
        def at(idx,side):
            v=inc[idx,side]
            Tf=T[idx,None]*np.exp(v[:,:,1])
            sf=s[idx,None]*np.exp(v[:,:,0]+A[idx,None]*(self.qc2-c2[idx,None]))
            vpface=vp[idx,None,:]+v[:,:,2:4]
            vcart=np.einsum('ngi,nij->ngj',vpface,self.basis[idx])
            vv=transport(vcart.reshape(-1,3),np.repeat(m.xyz[idx],self.qc.shape[1],axis=0),self.nodes.reshape(-1,3)).reshape(*self.qc.shape,3)
            uf=U[idx,None,None]*self.node_k+vv
            Uf=np.sum(uf*self.node_east,axis=2)/self.qc
            Vf=np.sum(uf*self.node_north,axis=2)
            return sf,Tf,Uf,Vf
        return at(l,self.left_idx),at(r,self.right_idx)
_core.Operator=Operator

def run(*a,**kw):
    q,info=_core.run(*a,**kw)
    info['reconstruction']='local_equilibrium_vector'
    return q,info
