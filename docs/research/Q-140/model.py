"""Actual Q134 settled surface -> Q80/Q58 closed thermal face routing.
No source release, no water/heat grant; optional separate actual contact replay."""
from pathlib import Path
import sys,importlib.util,math,hashlib
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-134'))
spec=importlib.util.spec_from_file_location('q140_q134',D/'Q-134/model.py');q134=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q134;spec.loader.exec_module(q134);sys.path.pop(0)
q122=q134.q122;q116=q122.q116;q80=q122.q86.q80;q48=q80.q48;G=q80.G;RHO=q80.RHO;TM=q80.TM
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()

def route(fp,T,I,L,C,tag,dt=60.,steps=60,omega=0.,enabled=True):
    """Same Q80 receiving energy/phase and native Q58 frozen liquid volumes.
    Q74 source is not opened (none created). Particle label is passive,
    perfectly mixed in each cell; only explicit last fall packet is labelled.
    No unmeasured retention permeability or phase-change timescale."""
    if not (math.isfinite(dt)and dt>0 and type(steps)is int and 0<=steps<=10000 and type(enabled)is bool):raise ValueError('finite route controls')
    g=fp['g'];p=q48.Friction();A=g.area;z=fp['z'].ravel();shape=g.shape
    T,I,L,C,tag=[np.asarray(x,float).ravel().copy()for x in (T,I,L,C,tag)]
    if not all(x.shape==A.shape and np.all(np.isfinite(x))for x in(T,I,L,C,tag)) or np.any((I<0)|(L<0)|(C<=0)|(tag<0)|(tag>I+L+1e-9)) or np.any((L>0)&(T<TM)) or np.any((I>0)&(T>TM)):raise ValueError('finite phase and tag')
    W=I+L;L0=L.copy();W0=W.copy();tag0=tag.copy();thermal=lambda t,w,l:q122.solidH(t,w-l,l,C,A)
    E=thermal(T,W,L);E0=E.copy();v=L/RHO
    h=np.where(L>0,np.interp(T,q80.q51.TLIQ,q80.q51.HLIQ),0.)
    native=q80.q69.Routing(g,v.reshape(shape))._native
    colors=[tuple(np.asarray(x,dtype=np.int64 if j<2 else np.float64,order='C')for j,x in enumerate(c))for c in g.colors]
    rf2=fp['m'].radius**2*np.sum(q122.fineXYZ(fp)[...,:2]**2,axis=-1).ravel()
    events=[];nativeD=0.;Dface=0.;jremap=0.;upper=0.;upperTag=0.;boundRows=[];frozen=0.;maxDepth=float((L/(RHO*A)).max())
    for n in range(steps if enabled else 0):
      for cid in (range(4) if n%2==0 else range(3,-1,-1)):
        a,b,d,w=colors[cid];va=v[a].copy();vb=v[b].copy();acc=np.zeros(3)
        # Prestep upper bracket of actual BE face transfer, including when
        # tiny mathematical root is below representable stock quantum.
        D0=(g.z[a]-g.z[b])+va/A[a]-vb/A[b];src=np.where(D0>=0,a,b);dst=np.where(D0>=0,b,a)
        over=v[src]/A[src]-np.maximum(0.,g.z[dst]-g.z[src]);D0=abs(D0)
        speed=q48.speed(over,D0/d,p);bound=dt*w*np.maximum(0.,over)*speed*RHO
        bound=np.minimum(bound,L[src]);bound=np.minimum(bound,RHO*D0/(1/A[src]+1/A[dst]));upper+=float(bound.sum());upperTag+=float(np.sum(bound*np.divide(tag[src],W[src],out=np.zeros_like(bound),where=W[src]>0)))
        native(v,g.z,A,a,b,d,w,len(a),dt,p.nu,p.n,p.g,acc);nativeD+=float(acc[0])*G*RHO
        colorGross=0.
        for k in np.flatnonzero((v[a]!=va)|(v[b]!=vb)):
          i,j=int(a[k]),int(b[k]);oi,oj=float(va[k]),float(vb[k]);s,r,oldv=(i,j,oi)if v[i]<oi else(j,i,oj)
          dm=min(float(L[s]),(oldv-float(v[s]))*RHO)
          if dm<=0:raise ArithmeticError('positive represented debit required')
          ls,lr=float(L[s]),float(L[r]);ns,nr=ls-dm,lr+dm;hs=q80.hydro(ls,A[s],G)-q80.hydro(ns,A[s],G);hr=q80.hydro(nr,A[r],G)-q80.hydro(lr,A[r],G)
          Hd=dm*h[s];D=G*(g.z[s]-g.z[r])*dm+hs-hr
          if D< -1e-10 or dm>bound[k]+1e-9:raise ArithmeticError('head/stock/bracket')
          td=dm*tag[s]/W[s];tag[s]-=td;tag[r]+=td;W[s]-=dm;W[r]+=dm;E[s]-=Hd+hs;E[r]+=Hd+hr
          j=omega*(rf2[s]-rf2[r])*dm;jremap+=j;Dface+=D;colorGross+=dm
          for idx,tempL in ((s,ns),(r,nr)):
            T[idx],L[idx],h[idx],_,_=q80.phase(float(W[idx]),float(E[idx]),float(C[idx]),float(A[idx]),G)
            v[idx]=L[idx]/RHO
          fr=max(0.,nr-L[r]);frozen+=fr
          events.append((n,cid,k,s,r,dm,td,D,Hd,hs,hr,j,fr))
        boundRows.append((n,cid,float(bound.sum()),colorGross))
        maxDepth=max(maxDepth,float((L/(RHO*A)).max()))
    Ef=thermal(T,W,L);resE=np.sum((Ef-E0).astype(np.longdouble))+np.sum((G*z*(W-W0)).astype(np.longdouble))+np.longdouble(Dface)
    resJ=np.sum((np.longdouble(omega)*rf2.astype(np.longdouble))*(W-W0).astype(np.longdouble),dtype=np.longdouble)+np.longdouble(jremap)
    ev=np.array(events,float).reshape((-1,13));gross=float(ev[:,5].sum());gt=float(ev[:,6].sum())
    jbound=float(8*np.sum(np.abs(omega*rf2)*(np.spacing(W0)+np.spacing(W)))*max(1,len(ev)))
    if abs(float(W.sum()-W0.sum()))>1e-7 or abs(float(tag.sum()-tag0.sum()))>1e-9 or np.any(tag<-1e-9) or np.any(tag>W+1e-9) or abs(float(resE))>max(1.,1e-13*np.abs(E0).sum()) or abs(float(resJ))>jbound+1e-8 or abs(nativeD-Dface)>1e-7:raise ArithmeticError(('route closure',float(resE),float(resJ),nativeD,Dface))
    # No geographic 1 mm threshold asserted. Explicit geometric diagnostic:
    # this depth would require known water inventory alone, not river width.
    info=dict(grossKg=gross,tagGrossKg=gt,tagInitialKg=float(tag0.sum()),tagFinalKg=float(tag.sum()),tagUpperBracketKg=upperTag,grossUpperBracketKg=upper,routeSteps=steps if enabled else 0,dt=dt,faceDissJ=Dface,nativeDissJ=nativeD,groundAngularRemap=jremap,thermalAndPEClosureJ=float(resE),absoluteAngularClosure=float(resJ),absoluteAngularULPBound=jbound,waterResidualKg=float(W.sum()-W0.sum()),tagResidualKg=float(tag.sum()-tag0.sum()),frozenReceivingKg=frozen,faceTransfers=len(ev),maxDepthM=maxDepth,openingLiquidKg=float(L0.sum()),finalLiquidKg=float(L.sum()),finalIceKg=float((W-L).sum()),oneMillimetreAreaInventoryKg=float(RHO*.001*A.sum()),oneMillimetreSmallestCellInventoryKg=float(RHO*.001*A.min()))
    ar=dict(A=A.reshape(shape),z=z.reshape(shape),C=C.reshape(shape),openingW=W0.reshape(shape),openingE=E0.reshape(shape),tag0=tag0.reshape(shape),T1=T.reshape(shape),I1=(W-L).reshape(shape),L1=L.reshape(shape),E1=Ef.reshape(shape),tag1=tag.reshape(shape),events=ev,bounds=np.array(boundRows,float).reshape((-1,4)),rf2=rf2.reshape(shape),dx=g.dx,dy=np.array(g.dy))
    return ar,info
