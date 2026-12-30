#!/usr/bin/env python3
"""Finite geometry-only topology counterexample. No geographic inference."""
import json, math
from collections import deque
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
HERE=Path(__file__).resolve().parent
N=6
V=.005
L=.1
nodes=[(x,y,z) for x in range(N) for y in range(N) for z in range(N)]
idx={p:i for i,p in enumerate(nodes)}
edges=[(i,idx[tuple(p[k]+(axis==k) for k in range(3))],axis) for i,p in enumerate(nodes) for axis in range(3) if p[axis]+1<N]
M=len(edges)
src={i for i,p in enumerate(nodes) if p[0]==0}
snk={i for i,p in enumerate(nodes) if p[0]==N-1}
cuts=[[j for j,(u,v,a) in enumerate(edges) if a==0 and nodes[u][0]==x] for x in range(N-1)]
corridor=sorted(range(M),key=lambda j:(edges[j][2]!=0,nodes[edges[j][0]][1],nodes[edges[j][0]][2],nodes[edges[j][0]][0],edges[j][2]))
def allocate(amount, order):
    a=np.zeros(M); k=int(math.floor(amount+1e-12))
    a[order[:k]]=1
    if k<M:a[order[k]]=max(0.,amount-k)
    return a
def states(q, seed=0):
    closed=np.zeros(M); rem=(1-q)*M
    for layer in [2,1,3,0,4]:
        group=cuts[layer]; f=min(1.,max(0.,rem/len(group)))
        closed[group]=f; rem-=len(group)*f
    other=[j for j,(_,_,a) in enumerate(edges) if a!=0]
    closed[other]=min(1.,max(0.,rem/len(other)))
    return dict(uniform=np.full(M,q),transverse_baffle=1-closed,
        longitudinal_corridors=allocate(q*M,corridor),
        random=allocate(q*M,np.random.default_rng(seed).permutation(M)))
def reach(adj,seeds):
    seen=set(seeds); todo=deque(seeds); dist={u:0 for u in seeds}
    while todo:
        u=todo.popleft()
        for v,_ in adj[u]:
            if v not in seen:seen.add(v);todo.append(v);dist[v]=dist[u]+1
    return seen,dist
def solve(a):
    assert min(a)>=-1e-12 and max(a)<=1+1e-12
    a=np.clip(a,0,1); g=a*a
    adj=[[] for _ in nodes]
    for j,(u,v,_) in enumerate(edges):
        if g[j]>1e-24:adj[u].append((v,j));adj[v].append((u,j))
    left,dl=reach(adj,src);right,_=reach(adj,snk);both=left&right
    p=np.zeros(len(nodes));p[list(src| (left-right))]=1
    inner=[u for u in both if u not in src|snk]; row={u:i for i,u in enumerate(inner)}
    rr=[];cc=[];dd=[];b=np.zeros(len(inner))
    for u in inner:
        i=row[u];rr.append(i);cc.append(i);dd.append(sum(g[j] for _,j in adj[u]))
        for v,j in adj[u]:
            if v in row:rr.append(i);cc.append(row[v]);dd.append(-g[j])
            elif v in src:b[i]+=g[j]
    if inner:p[inner]=spsolve(coo_matrix((dd,(rr,cc)),shape=(len(inner),len(inner))).tocsr(),b)
    flow=np.asarray([g[j]*(p[u]-p[v]) for j,(u,v,_) in enumerate(edges)])
    net=np.zeros(len(nodes))
    for j,(u,v,_) in enumerate(edges):net[u]+=flow[j];net[v]-=flow[j]
    Qin=sum(net[list(src)]);Qout=-sum(net[list(snk)])
    diss=sum(g[j]*(p[u]-p[v])**2 for j,(u,v,_) in enumerate(edges))
    err=max(abs(Qin-Qout),abs(Qin-diss),max(abs(net[list(set(range(len(nodes)))-src-snk)])))
    assert err<1e-9
    conn=[j for j,(u,v,_) in enumerate(edges) if u in both and v in both and a[j]>1e-12]
    accessible=[j for j,(u,v,_) in enumerate(edges) if u in left|right and v in left|right and a[j]>1e-12]
    active=[j for j in conn if abs(flow[j])>1e-12]
    return dict(G_over_G0=max(0.,float(Qin/(N*N/(N-1)))),
      open_volume_fraction=float(sum(a)/M),spanning_component_volume_fraction=float(sum(a[conn])/M),
      face_accessible_volume_fraction=float(sum(a[accessible])/M),nonzero_flow_volume_fraction=float(sum(a[active])/M),
      spanning_lumen_surface_fraction=float(sum(np.sqrt(a[conn]))/M),all_lumen_surface_fraction=float(sum(np.sqrt(a))/M),
      minimum_x_cut_open_area_fraction=float(min(sum(a[c])/len(c) for c in cuts)),
      shortest_spanning_path_edges=min((dl[i] for i in snk if i in dl),default=None),kirchhoff_error=float(err))
def concise(q, seed=0):
    data={name:solve(a) for name,a in states(q,seed).items()}
    assert all(abs(v["open_volume_fraction"]-q)<1e-12 for v in data.values())
    assert abs(data["uniform"]["G_over_G0"]-q*q)<1e-10
    assert all(0<=v["G_over_G0"]<=1+1e-10 for v in data.values())
    return data
def summary(q,count):
    d=concise(q); en=[solve(states(q,j)["random"]) for j in range(count)]; val=np.asarray([x["G_over_G0"] for x in en])
    return dict(open_fraction=q,deterministic={k:v for k,v in d.items() if k!="random"},
       random=dict(seeds=count,spanning_count=sum(x["shortest_spanning_path_edges"] is not None for x in en),
          min=float(min(val)),q05=float(np.quantile(val,.05)),median=float(np.median(val)),q95=float(np.quantile(val,.95)),max=float(max(val))))
def mixed(q,alpha):
    a=(1-alpha)*q+alpha*states(q)["transverse_baffle"]
    area=[float(np.mean(a[c])) for c in cuts]
    return 0. if min(area)<1e-12 else (N-1)/sum(v**-2 for v in area)
def main():
    obs=json.loads((HERE.parent.parent/'Q-36/microstructure/observations.json').read_text())
    rows=[]
    for i,(name,ws,f,loss) in enumerate(obs["rows"]):
        q=1-f/100; d=summary(q,48); measured=1-loss/100
        det={k:v["G_over_G0"] for k,v in d["deterministic"].items()}
        lo=min(*det.values(),d["random"]["min"]);hi=max(*det.values(),d["random"]["max"])
        rows.append(dict(sample=name,partition="train" if i<6 else "heldout",measured_porosity_loss_percent=f,
           observed_dry_k_ratio=measured,conditional_graph_open_fraction=q,scenarios=det,random=d["random"],scenario_envelope=[lo,hi],inside=lo<=measured<=hi))
    def loss(alpha):
        return sum((mixed(r["conditional_graph_open_fraction"],alpha)-r["observed_dry_k_ratio"])**2 for r in rows[:6])
    opt=minimize_scalar(loss,bounds=(0,1),method="bounded")
    alpha=min([0.,float(opt.x),1.],key=loss)
    for r in rows:
        q=r["conditional_graph_open_fraction"];r["fixed_alpha_prediction"]=mixed(q,alpha)
        assert abs(solve((1-alpha)*q+alpha*states(q)["transverse_baffle"])["G_over_G0"]-r["fixed_alpha_prediction"])<1e-10
    fit=dict(alpha=alpha,train_MAE_pp=100*np.mean([abs(r["fixed_alpha_prediction"]-r["observed_dry_k_ratio"]) for r in rows[:6]]),
             heldout_MAE_pp=100*np.mean([abs(r["fixed_alpha_prediction"]-r["observed_dry_k_ratio"]) for r in rows[6:]]))
    grid=[summary(q,128) for q in [0,.05,.10,.14,.20,.25,.30,.40,.50,.70,.85,.90,.93,.95,.99,1]]
    assert concise(.93)["transverse_baffle"]["G_over_G0"]<1e-12
    assert concise(.95)["transverse_baffle"]["G_over_G0"]>0
    assert concise(.14)["longitudinal_corridors"]["shortest_spanning_path_edges"]==N-1
    for q in [0,1]:assert all(abs(v["G_over_G0"]-q)<1e-10 for v in concise(q).values())
    output=dict(geometry=dict(nodes=len(nodes),edges=M,tube_length_m=L,radius_m=math.sqrt(V/M/(math.pi*L)),
         pore_void_m3=V,full_cut_volume_fraction=len(cuts[0])/M,normalized_baseline_G=N*N/(N-1)),
         scope="Counterexample only, dry gas and CT constraints not transferred",grid=grid,zhang_conditional=rows,zhang_fixed_alpha_challenge=fit)
    (HERE/'results.json').write_text(json.dumps(output,indent=2)+"\n")
    print("PASS volume, Kirchhoff, energy, uniform, cut threshold, corridor, empty/full")
    print(fit)
    for x in grid:print(x["open_fraction"],{k:round(v["G_over_G0"],6) for k,v in x["deterministic"].items()},x["random"]["spanning_count"],round(x["random"]["median"],6))
if __name__=="__main__":main()
