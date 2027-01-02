"""Conservative two-discrete-ordinate solar transfer with explicit direct beam.

Optical depth increases downward; diffuse flux ordinates +/-1/sqrt(3), direct
mu0=.5. Rayleigh azimuth-average has zero P2 at these diffuse ordinates;
this is the corresponding two-point closure, not the reference delta-Eddington.
"""
import numpy as np
MU=1/np.sqrt(3.)
MU0=.5
ALBEDO=.2

def need(ok,msg):
    if not ok: raise AssertionError(msg)

def layers(taua,taur):
    """Stable layer response (r,t,s_up,s_down,b_direct), per rank/wavelength."""
    tau=taua+taur
    need(np.all(taua>=0) and np.all(taur>=0) and np.isfinite(tau).all(),'negative or nonfinite optical depth')
    w=np.divide(taur,tau,out=np.zeros_like(tau),where=tau>0)
    # gamma*tau = sqrt(abs * total)/mu, never subtract two nearly equal ω's
    gam=np.sqrt(np.divide(taua,tau,out=np.zeros_like(tau),where=tau>0))/MU
    a=(1-w/2)/MU; b=w/(2*MU); s=w/(2*MU0); k=1/MU0
    z=gam*tau
    ex=np.exp(-z)
    sh=np.divide(-np.expm1(-2*z),2*gam,out=tau.copy(),where=gam>0)
    den=(1+ex**2)/2+a*sh
    tr=ex/den; r=b*sh/den
    beam=np.exp(-k*tau)
    # Direct particular solution e^{-k*tau}(vD,vU). No resonance k>1/MU.
    det=k*k-gam*gam
    vd=-s*(a+b+k)/det
    vu=s*(k-a-b)/det
    su=vu*(1-tr*beam)-r*vd
    sd=vd*(beam-tr)-r*vu*beam
    need(np.min(su)>-1e-12 and np.min(sd)>-1e-12,'negative beam scattering source')
    su=np.maximum(su,0); sd=np.maximum(sd,0)
    need(np.max(r+tr)<=1+1e-12,'diffuse optical energy creation')
    need(np.max(su+sd+beam)<=1+1e-12,'beam optical energy creation')
    return r,tr,su,sd,beam

def solve(taua,taur,ground=ALBEDO):
    """Solve unit horizontal incident flux each spectral rank. Bottom-to-top adding then reconstruct top-to-bottom."""
    need(taua.ndim==3 and taua.shape[0]>0 and np.all(np.isfinite(taua)) and 0<=ground<=1,'bad transfer input')
    taur=np.broadcast_to(taur,taua.shape)
    r,t,su,sd,beam=layers(taua,taur)
    shape=taua.shape
    # Effective lower stack: U_j = A_j D_j + J_j B_j.
    A=np.empty((shape[0]+1,*shape[1:])); J=np.empty_like(A)
    A[-1]=J[-1]=ground
    for i in range(shape[0]-1,-1,-1):
        den=1-r[i]*A[i+1]
        need(np.all(den>0),'singular reflection problem')
        A[i]=r[i]+t[i]*t[i]*A[i+1]/den
        J[i]=su[i]+t[i]*(A[i+1]*(sd[i]+r[i]*J[i+1]*beam[i])/den+J[i+1]*beam[i])
    D=np.zeros_like(A); B=np.ones_like(A); U=np.zeros_like(A)
    U[0]=J[0]
    for i in range(shape[0]):
        den=1-r[i]*A[i+1]
        D[i+1]=(t[i]*D[i]+(sd[i]+r[i]*J[i+1]*beam[i])*B[i])/den
        B[i+1]=B[i]*beam[i]
        U[i+1]=A[i+1]*D[i+1]+J[i+1]*B[i+1]
    net=B+D-U
    drop=net[:-1]-net[1:]
    need(np.isfinite(net).all() and np.min(net)>-1e-10 and np.max(net)<1+1e-10,'nonphysical net flux')
    need(np.min(drop)>-1e-10,'negative absorption at a layer')
    need(np.max(np.abs(U[-1]-ground*(D[-1]+B[-1])))<1e-12,'ground boundary')
    need(np.max(np.abs(U[0]+net[-1]+drop.sum(axis=0)-1))<1e-10,'column energy conservation')
    # Recheck two-point scattering equations on the *reconstructed* boundary profiles.
    dd=t*D[:-1]+r*U[1:]+sd*B[:-1]
    uu=r*D[:-1]+t*U[1:]+su*B[:-1]
    need(max(np.abs(dd-D[1:]).max(),np.abs(uu-U[:-1]).max())<1.e-10,'stack interface residual')
    return dict(D=D,U=U,B=B,net=net)

def controls():
    e=np.zeros((3,1,1))
    refs={}
    for name,g,a,s in [
        ('transparent',.2,e,e),
        ('pure_absorber',.2,np.array([.1,.35,1.05])[:,None,None],e),
        ('conservative',.2,e,np.array([1.,5.,100.])[:,None,None]),
        ('thick_conservative_mirror',1.,e,np.array([.1,1000.,3000.])[:,None,None]),
        ('thick_absorber',.2,np.array([.1,1000.,3000.])[:,None,None],e),
        ('near_resolved_zero',.2,np.array([1e-30,1e-20,1e-15])[:,None,None],np.array([.1,1e-30,1e-15])[:,None,None])]:
        z=solve(a,s,g); R=float(z['U'][0,0,0]); A=float(z['net'][-1,0,0]); air=float(z['net'][0,0,0]-A)
        if name=='transparent': need(abs(R-g)<1e-14 and abs(A-(1-g))<1e-14 and abs(air)<1e-14,'transparent')
        if name=='pure_absorber':
            depth=a.sum();b=np.exp(-depth/MU0)
            need(abs(A-(1-g)*b)<1e-13 and abs(R-g*b*np.exp(-depth/MU))<1e-13,'analytic pure absorption')
        if name=='conservative':need(abs(air)<1e-12 and abs(R+A-1)<1e-12,'conservative')
        if name=='thick_conservative_mirror':need(abs(air)<1e-9 and abs(R-1)<1e-9 and abs(A)<1e-10,'mirror')
        if name=='thick_absorber': need(abs(R)<1e-13 and abs(A)<1e-13 and abs(air-1)<1e-13,'thick absorber')
        refs[name]=dict(reflected=R,surface_absorbed=A,air_absorbed=air,closure=R+A+air-1)
    return refs
