"""Independent 65-digit equilibrium oracle. No imports from the JS solver.
Use DIC as amount coordinate and eliminate *gas* analytically before solving charge
instead of charge at postulated pressure followed by an outer carbon-mass iteration.
Single-contact experiment, not a simulator of mineral inventories or a site pH.
"""
from decimal import Decimal as D, getcontext
from math import log10
getcontext().prec=65
Z=D(0); O=D(1); MW=D('0.01801528')
def dec(x):return D(str(x))
def psolve(packet,k,law="piston"):
    W=dec(packet['waterKg']); P=dec(packet['pressureAtm']); gc=dec(packet['gasCO2Mol'])
    B=dec(packet['nonCO2DryMol'])+dec(packet['waterVaporMol']); total=gc+dec(packet.get('liquidCarbonMol',0))
    acid=dec(packet.get('HClmol',0));base=dec(packet.get('NaOHmol',0)); A=base-acid
    K0,K1,K2,Kw=[dec(k[x]) for x in ('K0','K1','K2','Kw')]
    G0=B+gc; Wb=W+MW*base; p0=P*gc/G0
    assert P>0 and G0>0 and min(W,B,total,acid,base,K0,K1,K2)>=0 and Kw>0
    def result(h,n,g,p,ep,phase,alf):
        d0,d1,d2=alf
        wf=(Wb-MW*n*(d1+d2))/(1+MW*Kw/h) if W else Z
        H=h*wf; OH=Kw/h*wf
        return dict(aqMol=float(n),CO2star=float(n*d0),HCO3=float(n*d1),CO3=float(n*d2),
            freeWaterKg=float(wf),H=float(H),OH=float(OH),pHm=float(-h.log10()) if W else None,
            phase=phase,gasCO2PartialAtm=float(p) if p is not None else None,equivalentAqueousPressureAtm=float(ep),
            finalGasCO2Mol=float(g) if g is not None else None,
            chargeResidualMol=float(H-OH+(A if W else 0)-n*(d1+2*d2)),
            carbonResidualMol=float(total-n-g) if g is not None else None,
            formalWaterResidualKg=float(wf+MW*(n*(d1+d2)+OH)-(Wb if W else 0)))
    if not W:
        g=None if law=='imposed' else total
        p=p0 if g is None else P*g/(G0 if law=='rigid' else B+g)
        return result(O,Z,g,p,p,'gas-present',(O,Z,Z))
    def evalH(h,full=False):
        den=h*h+K1*h+K1*K2; d0=h*h/den; d1=K1*h/den; d2=K1*K2/den
        # W_f=[W+MW(base)-MW(nHCO3+nCO3)]/[1+MW(Kw/h)].
        # nD = (K0 W_b) p / (d0*(1+MW*Kw/h)+MW*(d1+d2)*K0*p).
        U=K0*Wb; v=d0*(O+MW*Kw/h); z=MW*(d1+d2)*K0
        def dissolved(p):return U*p/(v+z*p)
        def pressure(n):return P*n/G0 if law=='rigid' else P*n/(B+n)
        phase='gas-present'
        if law=='imposed':
            g=None; p=eqp=p0; n=dissolved(p)
        elif law=='piston' and B==0:
            ns=dissolved(P)
            if total>ns: n=ns;g=total-n;p=eqp=P
            else:
                n=total;g=Z;p=None;phase='no-gas';eqp=n*v/(U-z*n)
        else:
            C=U*P; E=v*(G0 if law=='rigid' else B);F=z*P+(0 if law=='rigid' else v)
            L=E+C-F*total
            if F==0:g=total*E/(E+C)
            else:
                rad=(L*L+4*F*E*total).sqrt()
                g=(2*E*total/(L+rad) if L>=0 else (rad-L)/(2*F))
            p=eqp=pressure(g);n=dissolved(p)
        if full:return result(h,n,g,p,eqp,phase,(d0,d1,d2))
        wf=(Wb-MW*n*(d1+d2))/(1+MW*Kw/h)
        return wf*(h-Kw/h)+A-n*(d1+2*d2)
    lo,hi=D('1e-26'),D('1e4')
    assert evalH(lo)<0<evalH(hi),'unbracketed independent charge for declared test input'
    # Geometric bisection treats acidic and alkaline controls symmetrically.
    for _ in range(150):
        h=(lo*hi).sqrt()
        if evalH(h)<0:lo=h
        else:hi=h
    return evalH((lo*hi).sqrt(),True)

# Primary Harned-Davis fit only within data support. K0: mol/kg(H2O)/atm.
HD={0:(2385.73,14.0184,.0152642),.2:(2347.16,13.8090,.0149259),.5:(2309.60,13.6316,.0146492),1:(2195.84,12.9875,.0136050),2:(1912.43,11.2968,.0108268),3:(1622.96,9.5253,.0078770)}
def warm_k(t,m):
    if not(0<=t<=50 and 0<=m<=3):raise ValueError('H-D source domain')
    T=t+273.15
    def logk(s):
        a,b,c=HD[s];return a/T-b+c*T
    if m in HD:l=logk(m)
    else:
        lo=max(s for s in HD if s<m);hi=min(s for s in HD if s>m)
        l=logk(lo)+(logk(hi)-logk(lo))*(m-lo)/(hi-lo)
    return 10**l

def primary_score():
    # Held out: He and Morse, 1993, measured pCO2 and aqueous molal carbon; mNaCl within H-D support.
    saline=[]
    for T,p,obs in ((0,.966,[63.6,57.8,45.7,39.5]),(25,.039,[1.20,1.10,.90,.80]),(50,.854,[15.5,14.7,13.3,10.6])):
        for m,ob in zip([.5,1,2,3],obs):
            pred=warm_k(T,m)*p*1000
            saline.append(dict(T_C=T,p_atm=p,m_NaCl=m,observed_mmol_per_kgH2O=ob,predicted_mmol_per_kgH2O=pred,error_pct=100*(pred/ob-1)))
    # Hantzsch & Vagt (1901): doubly measured gas/solution concentrations. Under ideal gas only.
    # Density 0.988–1 kg/L envelope at 0–50 C retained for conversion; no asserted exact rho.
    historical=[]
    for T,Cl,Cg in [(0,8.05,4.08),(10,6.86,4.96),(20,4.68,4.27),(30,3.59,4.18),(40,3.05,4.16),(50,2.68,4.27)]:
        p=Cg/1000*.08205736608*(T+273.15)
        pr=warm_k(T,0)*p*1000
        historical.append(dict(T_C=T,pCO2_atm_from_air_ideal=p,measured_mmol_L=Cl,pred_bounds_mmol_L=[pr*.9880,pr],error_pct_bounds=[100*(pr*.9880/Cl-1),100*(pr/Cl-1)]))
    return dict(saline=saline,historical_pure_water=historical)
