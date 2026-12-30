"""Independent exact shock-tube density/velocity/pressure solution, gamma-law Euler."""
import numpy as np
from scipy.optimize import brentq

def solve(x,t,left,right,gamma):
    rl,ul,pl=left;rr,ur,pr=right
    cl=np.sqrt(gamma*pl/rl);cr=np.sqrt(gamma*pr/rr)
    def wave(p,r,p0,c):
        if p>p0:return (p-p0)*np.sqrt((2/((gamma+1)*r))/(p+(gamma-1)/(gamma+1)*p0))
        return 2*c/(gamma-1)*((p/p0)**((gamma-1)/(2*gamma))-1)
    ps=brentq(lambda p:wave(p,rl,pl,cl)+wave(p,rr,pr,cr)+ur-ul,1e-12,max(pl,pr)*100)
    us=.5*(ul+ur+wave(ps,rr,pr,cr)-wave(ps,rl,pl,cl))
    s=x/t; out=np.zeros((3,len(x)))
    for i,xi in enumerate(s):
        if xi<us:
            r,u,p,c,sgn=rl,ul,pl,cl,-1
        else:r,u,p,c,sgn=rr,ur,pr,cr,1
        if ps>p:
            speed=u+sgn*c*np.sqrt((gamma+1)/(2*gamma)*ps/p+(gamma-1)/(2*gamma))
            if sgn*(xi-speed)>0:val=(r,u,p)
            else:val=(r*(ps/p+(gamma-1)/(gamma+1))/((gamma-1)/(gamma+1)*ps/p+1),us,ps)
        else:
            cstar=c*(ps/p)**((gamma-1)/(2*gamma)); head=u+sgn*c;tail=us+sgn*cstar
            if sgn*(xi-head)>0:val=(r,u,p)
            elif sgn*(xi-tail)<0:val=(r*(ps/p)**(1/gamma),us,ps)
            else:
                uf=2/(gamma+1)*(-sgn*c+(gamma-1)/2*u+xi)
                cf=2/(gamma+1)*(c+sgn*(gamma-1)/2*(xi-u))
                val=(r*(cf/c)**(2/(gamma-1)),uf,p*(cf/c)**(2*gamma/(gamma-1)))
        out[:,i]=val
    return out,ps,us
