"""SR6-08(2011) Eq.1 and table 2 at 0.1 MPa, independent literature comparator.
Use only Gibbs-energy coefficients from Table 1, not a fit to our candidate.
"""
import numpy as np,json
import thermo as t
A=np.array([-1.661470539e5,2.708781640e6,-1.557191544e8]);N=np.array([4,5,7])
B=np.array([-.8237426256,1.908956353,-2.017597384,.8546361348]);M=np.array([2,3,4,5])
def cp0(T):
    tau=T/10;alpha=10/(593-T);beta=10/(T-232)
    return -461.51805*(-8.983025854+tau*np.sum(N*(N+1)*A*alpha**(N+2))+tau*np.sum(M*(M+1)*B*beta**(M+2)))
ref=cp0(298.15);assert abs(ref-4181.44618)<.0001
p=t.Parameters();rows=[]
for T in [273.16,280.,290.,298.15,300.,310.]:
    q=float(t.phase_cp(T,'liquid',p));r=float(cp0(T));rows.append(dict(T=T,MK_derivative_cp=q,IAPWS_reference_cp=r,relative_error=(q-r)/r))
print(json.dumps(dict(source='IAPWS SR6-08(2011), 0.1 MPa Eq1, tables 1/2/8, https://iapws.org/public/documents/fKF3T/LiquidWater.pdf',reference_sample_298_15=ref,rows=rows,max_relative=float(max(abs(x['relative_error']) for x in rows))),indent=2))
