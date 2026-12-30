"""Nonlinear caloric frozen-area EC pair on a plane, no spherical source/phase proof."""
import numpy as np
from thermo import quantities,phase_enthalpy,phase_entropy,entropy_area
L=np.longdouble
def logmean(a,b):
    if a<0 or b<0:raise ValueError('negative logmean')
    if a==0 or b==0:return L(0.)
    if a==b:return a
    z=(b-a)/a
    return (b-a)/np.log1p(z) if abs(z)<L('.5') else (b-a)/(np.log(b)-np.log(a))
def gradient(q,p):
    q=np.asarray(q,dtype=L)[None,:];s,u,T,PI,w,v,d,i,C,R=(x[0] for x in quantities(q,p))
    if v<=0:raise ValueError('vacuum derivative not finite')
    K=np.dot(u,u)/2;be=1/T
    gd=phase_entropy(T,'dry',p)-be*(phase_enthalpy(T,'dry',p)-K)-p.R*(np.log(d)+1)
    gv=phase_entropy(T,'vapour',p)-be*(phase_enthalpy(T,'vapour',p)-K)-p.Rv*(np.log(v)+1)
    gi=phase_entropy(T,'ice',p)-be*(phase_enthalpy(T,'ice',p)-K)
    return np.r_[gd,-be*u,be,gi-gd,gv-gi]
def potential(q,p,n):
    s,u,T,PI,w,v,d,i,C,R=(x[0] for x in quantities(np.asarray(q,dtype=L)[None,:],p))
    return R*np.dot(u,n)
def hsec(Ta,Tb,p):
    # Average h over β interval exactly. Inverse-β linear term uses logmean,
    # inverse-β² integrates to Ta*Tb; constants remain unchanged, no cancellation.
    invlog=1/logmean(1/Ta,1/Tb)
    dry=p.cp*invlog
    vap=p.cpv*invlog+p.vapour_offset+p.href
    ice=(p.cpv-3.53068*p.Rv)*invlog+.00728332*p.Rv*Ta*Tb+p.vapour_offset+p.href-5723.265*p.Rv
    return dry,vap,ice
def flux(a,b,p,n):
    sa,ua,Ta,PIa,wa,va,da,ia,Ca,Ra=(x[0] for x in quantities(np.asarray(a,dtype=L)[None,:],p))
    sb,ub,Tb,PIb,wb,vb,db,ib,Cb,Rb=(x[0] for x in quantities(np.asarray(b,dtype=L)[None,:],p))
    u=(ua+ub)/2;un=np.dot(u,n);be=(1/Ta+1/Tb)/2
    fd=logmean(da,db)*un;fv=logmean(va,vb)*un;fi=(ia+ib)/2*un;fs=fd+fv+fi
    pp=(Ra+Rb)/(2*be);fm=fs*u+pp*n
    hd,hv,hi=hsec(Ta,Tb,p);fe=hd*fd+hv*fv+hi*fi+fs*np.dot(ua,ub)/2+pp*un
    return np.r_[fs,fm,fe,fv+fi,fv]
