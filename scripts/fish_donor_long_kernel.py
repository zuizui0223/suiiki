"""Observed donor initialization in fixed-clock boids; no outcome used in initialization."""
import numpy as np
from aquatic_monthly_matched import POLICIES
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import csr_matrix

class Net:
    def __init__(self,ids,edges,length,root):
        self.ids=ids;self.root=root;self.n=len(ids)
        adj=[{i:0.} for i in range(self.n)]
        for (i,j),w in zip(edges,length):
            assert i!=j and w>0
            adj[i][j]=float(w);adj[j][i]=float(w)
        width=max(map(len,adj));self.A=np.full((self.n,width),-1,int);self.D=np.zeros((self.n,width))
        for i,v in enumerate(adj):
            for j,(node,w) in enumerate(sorted(v.items())):self.A[i,j]=node;self.D[i,j]=w
        self.ix=np.maximum(self.A,0)
        self.dist=dijkstra(csr_matrix((np.r_[length,length],(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(self.n,self.n)),directed=False,indices=root)
    def access(self,st,orig,budget,upper,reactivate):
        if not orig:return [0.,0.]
        # Boolean path support per donor, with or without temporary inactivity.
        p=np.zeros((self.n,len(orig)),bool);p[list(orig),np.arange(len(orig))]=True
        arrived=np.zeros(len(orig),bool)
        for s in st:
            ok=s!=0 if upper else s==1
            if not reactivate:p&=ok[:,None]
            for _ in range(budget):
                active=p&ok[:,None]
                q=active[self.ix]&(self.A>=0)[:,:,None]
                q=q.any(1)&ok[:,None]
                p=p|q if reactivate else q
                arrived|=p[self.root]&ok[self.root]
        return [float(arrived.mean()),float((p[self.root]&(st[-1,self.root]!=0 if upper else st[-1,self.root]==1)).mean())]
    def neutral_exact(self,st,orig,budget):
        if not orig:return [0.,0.,0.]
        mass=np.zeros(self.n);mass[list(orig)]=1/len(orig)
        nothit=mass.copy();visit=0.
        for t in range(12*len(st)):
            wet=st[t//12]==1
            if t%(12//budget)==0:
                allowed=(self.A>=0)&wet[self.ix]&wet[:,None]
                w=np.where(allowed,np.exp(-.2*self.D/.72),0.)
                T=np.divide(w,w.sum(1,keepdims=True),out=np.zeros_like(w),where=w.sum(1,keepdims=True)>0)
                T[~wet,0]=0 # inactive stays at own node, not slot zero
                def step(p):
                    x=np.bincount(self.ix.ravel(),weights=(p[:,None]*T).ravel(),minlength=self.n)
                    x[~wet]+=p[~wet]
                    return x
                mass=step(mass);nothit=step(nothit)
            if wet[self.root]:
                nothit[self.root]=0
                if t>=12*(len(st)-1):visit+=mass[self.root]/12
        assert abs(mass.sum()-1)<1e-8
        return [float(1-nothit.sum()),float(visit),float(mass[st[-1]==1].sum())]
    def agents(self,st,orig,budget,policy,seed):
        if not orig:return [0.,0.,0.,0.]
        # All observed source reaches are possible initial locations, equal weights.
        n=24; rng=np.random.default_rng(seed);pos=rng.choice(orig,size=n)
        q=np.zeros((n,self.n));counts=np.zeros((len(st),n,self.n),np.int32);hit=np.zeros(n,bool)
        ii=np.arange(n);peer=~np.eye(n,dtype=bool);memory,social=POLICIES[policy]
        for t in range(12*len(st)):
            wet=st[t//12]==1;old=pos.copy();cand=self.A[old];ix=np.maximum(cand,0);active=wet[old]
            valid=(cand>=0)&wet[ix]&active[:,None]
            if memory:q*=.94
            util=(3.6*q[ii[:,None],ix] if memory else np.zeros(cand.shape))-.2*self.D[old]
            if social:
                neighbors=((cand[:,:,None]==old[None,None,:])&peer[:,None,:]).sum(2)
                util+=2*neighbors/np.maximum(1,neighbors.sum(1,keepdims=True))
            g=-np.log(-np.log(np.clip(rng.random(cand.shape),1e-12,1-1e-12)))
            choice=np.argmax(np.where(valid,util/.72+g,-np.inf),axis=1)
            if t%(12//budget)==0:pos=np.where(active,ix[ii,choice],old)
            assert np.all((~active)|wet[pos])
            if memory:q[ii[active],pos[active]]=.45+.55*q[ii[active],pos[active]]
            counts[t//12,ii[active],pos[active]]+=1
            hit|=active&(pos==self.root)
        train,test=counts[0],counts[-1];pooled=train.sum(0);base=(pooled+.5)/(pooled.sum()+.5*self.n)
        pp=(train+.5)/(train.sum(1,keepdims=True)+.5*self.n)
        return [float(hit.mean()),float(test[:,self.root].sum()/(n*12)),float(test.sum()/(n*12)),float(np.sum(test*np.log(pp/base))/(n*12))]
    def features(self,st,orig):
        out={}
        for budget in [4,12]:
            for tag,upper in [('lower',False),('upper',True)]:
                for re in [False,True]:
                    a,b=self.access(st,orig,budget,upper,re)
                    out[f'g_{budget}_{tag}_{int(re)}_ever']=a;out[f'g_{budget}_{tag}_{int(re)}_end']=b
            a=self.neutral_exact(st,orig,budget)
            for k,v in zip(['ever','root','active'],a):out[f'neutral_{budget}_{k}']=v
            for arm,h in [('actual',st)]:
                a=np.mean([self.agents(h,orig,budget,'both',seed) for seed in [20261229,20261230]],axis=0)
                for k,v in zip(['ever','root','active','niche'],a):out[f'{arm}_{budget}_{k}']=float(v)
        return out

def test():
    x=Net(np.arange(3),np.array([[0,1],[1,2]]),np.ones(2),2)
    wet=np.ones((3,3),int)
    assert x.access(wet,(0,),4,False,False)==[1.,1.]
    dry=wet.copy();dry[:,1]=0
    assert x.access(dry,(0,),4,False,True)==[0.,0.]
    assert x.agents(dry,(0,),12,'both',2)[0]==0
    assert abs(x.neutral_exact(dry,(0,),12)[0])<1e-10
    assert x.access(wet,(),4,False,True)==[0.,0.]
    long=np.tile(wet,(3,1));assert x.access(long,(0,),4,False,False)==[1.,1.];assert 0<=x.agents(long,(0,),4,'both',2)[0]<=1
    s=wet.copy();s[0,0]=0
    assert x.access(s,(0,),4,False,False)==[0.,0.]
    assert x.access(s,(0,),4,False,True)==[1.,1.]
