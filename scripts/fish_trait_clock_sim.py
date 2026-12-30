"""Fixed-clock trait mobility experiment, adapting pinned boids monthly kernel.
Low/high opportunity = 4/12 allowed decisions per month; not observed movement speeds.
All policies share 12 observation and memory ticks each month.
"""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
from aquatic_monthly_matched import POLICIES,simulate as original

def sim(ids,edges,length,states,root,seed,policy,budget):
    n=24;m=len(ids);adj=[{i:0.} for i in range(m)]
    for (i,j),w in zip(edges,length):
        assert i!=j and w>0
        adj[i][j]=float(w);adj[j][i]=float(w)
    width=max(map(len,adj));A=np.full((m,width),-1,int);D=np.zeros((m,width))
    for i,v in enumerate(adj):
        for j,(node,w) in enumerate(sorted(v.items())):A[i,j]=node;D[i,j]=w
    rng=np.random.default_rng(seed);pos=rng.choice(np.flatnonzero(states[0]==1),size=n)
    q=np.zeros((n,m));counts=np.zeros((3,n,m),np.int32);halves=np.zeros((2,n,m),np.int32)
    ii=np.arange(n);peer=~np.eye(n,dtype=bool);memory,social=POLICIES[policy]
    moves=0;travel=0.;unknown=0;stranded=0
    for t in range(36):
        wet=states[t//12]==1;known=states[t//12]>=0
        old=pos.copy();cand=A[old];ix=np.maximum(cand,0);active=wet[old]
        eligible=(cand>=0)&wet[ix]&active[:,None]
        if memory:q*=.94
        util=(3.6*q[ii[:,None],ix] if memory else np.zeros(cand.shape))-.2*D[old]
        if social:
            nbors=((cand[:,:,None]==old[None,None,:])&peer[:,None,:]).sum(2)
            util+=2*nbors/np.maximum(1,nbors.sum(1,keepdims=True))
        # Matched random draws even when an agent cannot take a movement decision.
        noise=-np.log(-np.log(np.clip(rng.random(cand.shape),1e-12,1-1e-12)))
        choice=np.argmax(np.where(eligible,util/.72+noise,-np.inf),axis=1)
        if t% (12//budget)==0:
            pos=np.where(active,ix[ii,choice],old)
            travel+=float(D[old,choice][active].sum())
        assert np.all((~active)|wet[pos])
        if memory:q[ii[active],pos[active]]=.45+.55*q[ii[active],pos[active]]
        counts[t//12,ii[active],pos[active]]+=1
        halves[int(t>=18),ii[active],pos[active]]+=1
        unknown+=int((~known[old]).sum());stranded+=int((known[old]&~active).sum());moves+=int((pos!=old).sum())
    assert counts.sum()+unknown+stranded==n*36
    train,test=counts[0],counts[2];pooled=train.sum(0);base=(pooled+.5)/(pooled.sum()+.5*m)
    pp=(train+.5)/(train.sum(1,keepdims=True)+.5*m)
    # Per-clock contribution (zeros for nonactive observations), not conditional niche specialization.
    gain=float(np.sum(test*np.log(pp/base))/(n*12))
    return dict(root=float(test[:,root].sum()/(n*12)),active=float(test.sum()/(n*12)),niche=gain,move=float(moves/(n*36)),km=travel/(n*3),unknown=unknown/(n*36),stranded=stranded/(n*36)),halves

def selftest():
    ids=np.arange(4);edges=np.array([[0,1],[1,2],[2,3]]);length=np.ones(3);s=np.array([[1,1,1,0],[1,0,1,1],[1,1,1,1]])
    for policy in POLICIES:
        v,c=sim(ids,edges,length,s,0,55,policy,12)
        a,*_=original(ids,edges,length,s,np.flatnonzero(s[0]==1),55,policy,substeps=12)
        assert np.array_equal(a,c),policy
        lo,_=sim(ids,edges,length,s,0,55,policy,4)
        assert lo["move"]<=1/3 and 0<=lo["root"]<=lo["active"]<=1
def main():
    selftest()
    pa=argparse.ArgumentParser();pa.add_argument("--shard",type=int,required=True);a=pa.parse_args()
    q=pd.read_csv("graph_mechanism/quarters.csv")
    assert not q.duplicated(["file","months"]).any()
    # Sorted striding balances quarter counts; only quarters in the frozen paired analysis.
    q=q.sort_values(["file","months"]).iloc[a.shard::8]
    s=pd.read_csv("network_states/reach_states.csv").set_index(["reach_id","month"]).state
    assert s.index.is_unique
    rows=[]
    for file,g in q.groupby("file"):
        with np.load(Path("station_network/networks")/file,allow_pickle=False) as z:ids=z["ids"];edges=z["edges"];length=z["edge_km"];root=int(z["root"])
        for months in g.months:
            st=s.reindex(pd.MultiIndex.from_product([ids,months.split(";")],names=["reach_id","month"])).fillna(-1).to_numpy(np.int8).reshape(len(ids),3).T
            assert (st[0]==1).any()
            for seed in [20261229,20261230]:
                rng=np.random.default_rng(seed+200000);perm=np.arange(len(ids));groups={}
                for i in range(len(ids)):
                    if i!=root:groups.setdefault((int(st[0,i]),*map(bool,st[:,i]>=0)),[]).append(i)
                for ix in groups.values():perm[ix]=rng.permutation(ix)
                sp=st[:,perm]
                assert np.array_equal(sp[0],st[0]) and np.array_equal(sp<0,st<0) and np.array_equal(sp[:,root],st[:,root]) and np.array_equal(np.sort(sp,axis=1),np.sort(st,axis=1))
                for arm,h,policy in [("actual",st,"both"),("neutral",st,"neutral"),("spatial",sp,"both")]:
                    for budget in [4,12]:
                        v,_=sim(ids,edges,length,h,root,seed,policy,budget)
                        rows.append(dict(file=file,months=months,seed=seed,arm=arm,budget=budget,**v))
    out=Path("trait_clock");out.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(out/f"shard_{a.shard}.csv",index=False)
    print("TRAIT_CLOCK_SHARD",a.shard,len(rows),flush=True)
if __name__=="__main__":main()
