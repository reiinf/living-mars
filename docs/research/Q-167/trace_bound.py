"""Finite-series/passive single-traversal bound, not infinite-series or full multiple-scattering theorem."""
from model import *
def bound():
 e=json.load(open(D/'Q-156/rejected-candidates.txt'))['heldfastresume']['opticalCandidates'][0]
 area=e['activeNPerM2']*np.pi*e['radiusM']**2;x=.001
 # For every evaluated x>=.001: N=ceil(x+6*cuberoot(x)+10), Re(a_n),Re(b_n)<=1 for passive sphere.
 # Therefore E <=4 N(N+2)/x². Conservative use ceil<=a+1, decreasing ratios in x.
 upper=float(4*(1+6*x**(-2/3)+11/x)*(1+6*x**(-2/3)+13/x)*area)
 # For x<.001 Rayleigh f=(m²-1)/(m²+2): n,k bound every piecewise interpolation knot.
 l=2*np.pi*e['radiusM']*1e6/x;w=np.r_[l,O.W[O.W>=l]];n,k=O.ri(e['temperatureK'],w);den=2+n.min()**2-k.max()**2
 F=1+3/den;ray=float(area*(4*x*F+8/3*x**4*F**2));assert ray<upper
 S=575.9336898775356;Tmax=270.;M=O.SIG*Tmax**4
 return dict(area=float(area),partialWaveTauBound=upper,RayleighTauBound=ray,RayleighMinN=float(n.min()),RayleighMaxK=float(k.max()),singleTraversalDirectWm2Bound=float(S*upper),singleTraversalThermalWm2Bound=float(1.66*M*upper),scope='Only finite computed spectral sum and one traversal at supplied TOA S and bounded 270K blackbody; not a bound for infinite-series remainder or full nonlinear multiple-scattering flux response')
if __name__=='__main__':print(json.dumps(bound(),indent=2))
