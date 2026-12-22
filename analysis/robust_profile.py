"""Worst-case change of a tabulated energy profile needed to reach a plateau.

Actual weights in each molecular state are optimised on the fixed support. A
dual obstruction (lower bound) and explicit feasible weights (upper bound)
must agree. No sampling accuracy or physical likelihood is assumed.
"""
from common import np,pd,RT,KT,I,verified,out,dump
from scipy.special import softmax
from scipy.optimize import linprog
P=1/501
def node_masses(sub,force):
    x0,g0=np.loadtxt(I/'01_pmf_1d.csv',delimiter=',',skiprows=1).T
    a=np.unique(np.r_[.5,x0[(x0>.5)&(x0<10.5)],2.,8.5,10.5])
    x=np.r_[np.linspace(a[:-1],a[1:],sub,endpoint=False).T.ravel(),10.5]
    g=np.interp(x,x0,g0)
    w=.5*(np.diff(x,prepend=x[0])+np.diff(x,append=x[-1]))
    b=np.log(w)-g/RT
    return x,softmax(b),softmax(b+force*x/KT)
def certificate(u,v,p,q):
    assert 0<p<q<1 and np.min(u)>0 and np.min(v)>0
    r=v/u
    # Slopes or optimal corners change only at these sorted breakpoints.
    knots=np.unique(np.r_[r, r*q/p, r*(1-q)/(1-p)])
    lo=0;hi=len(knots)-1
    while lo<=hi:
        j=(lo+hi)//2
        gamma=knots[j]
        g1=(1-q)*v-gamma*(1-p)*u
        g0=-q*v+gamma*p*u
        top=np.maximum(g1,g0)
        neg=np.maximum(-top,0).sum()
        pos=np.maximum(top,0).sum()
        if pos<=0 and neg>0:
            raise ValueError('No finite reweighting attains the target.')
        if pos<=0: raise ValueError('Degenerate common support.')
        C=max(1.,neg/pos)
        # At the dual optimum, two supporting assignments can be mixed
        # to enforce the zero-force occupancy exactly on this grid.
        corners=np.array([[1.,0.],[0.,1.],[C,0.],[0.,C]])
        vals=(corners[:,0]*(1-p)-corners[:,1]*p)[:,None]*u
        # Determine ties analytically, including the high-multiplier branch at a zero score.
        gL=r*(1-q)/(1-p)
        gR=r*q/p
        good=np.stack(((gamma>=gL)&(gamma<=r),(gamma>=r)&(gamma<=gR),gamma<=gL,gamma>=gR))
        low=np.argmin(np.where(good,vals,np.inf),axis=0)
        high=np.argmax(np.where(good,vals,-np.inf),axis=0)
        def res(c):return u@((1-p)*c[:,0]-p*c[:,1])
        l=corners[low];h=corners[high]
        a=res(l);b=res(h)
        if a>0:
            lo=j+1
        elif b<0:
            hi=j-1
        else:
            assert C>1.
            sol=(b*l-a*h)/(b-a) if b>a else l
            w=sol.sum(axis=1)
            pcheck=u@sol[:,0]/(u@w);qcheck=v@sol[:,0]/(v@w)
            assert abs(p-pcheck)<1e-11 and abs(q-qcheck)<1e-11
            assert w.min()>=1-1e-11 and w.max()<=C*(1+1e-11)
            assert abs(np.log(w.max()/w.min())-np.log(C))<1e-10
            assert abs(C*pos-neg)<1e-12*(1+neg)
            # The constructed label selects the upper tail (possibly with a split node).
            label=sol[:,0]/w
            assert np.min(np.diff(label))>=-1.e-12
            return C,gamma,w,label,pcheck,qcheck
    raise ValueError(('No supporting pair for this profile.',q,len(u),C,gamma,a,b))
def regular_lp(u,v,p,q):
    n=len(u)
    # Independent primal LP in the unscaled weights. Multiply the two
    # moment constraints by a common scale before presolve.
    from scipy.sparse import eye,csr_matrix,hstack,vstack
    E=eye(n,format='csr');Z=csr_matrix((n,1))
    one=csr_matrix(-np.ones((n,1)))
    A=vstack((hstack((-E,-E,Z)), hstack((E,E,one)),
              csr_matrix(np.r_[-(1-q)*v*1.e7,q*v*1.e7,0.][None,:])),format='csr')
    e=np.r_[(1-p)*u*1.e7,-p*u*1.e7,0.]
    a=linprog(np.r_[np.zeros(2*n),1.],A,np.r_[-np.ones(n),np.zeros(n+1)],
              e[None,:],[0.],method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert a.success,a.message
    return a.fun
def run():
    verified()
    rows=[];objects=[];lp=[]
    for sub in (1,4,16,64):
        for f in [10.,20.]:
            x,u,v=node_masses(sub,f)
            for c in (.5,1.,2.):
                q=P+c/10
                C,gamma,w,h,pcheck,qcheck=certificate(u,v,P,q)
                delta=RT*np.log(C)
                rows.append(dict(subdivision=sub,force_pN=f,threshold_nM=c,p0=P,required_p=q,
                        min_weight_ratio=C,dual_multiplier=gamma,minimum_span_kJmol=delta,
                        verified_p0=pcheck,verified_pF=qcheck))
                if sub==1 and f==20.:
                    obj=regular_lp(u,v,P,q);lp.append(abs(C-obj))
                    print('Independent LP',c,'discrepancy',lp[-1])
                    assert abs(C-obj)/C<1.e-7
                if sub==1 and c==1.:
                    objects.append(pd.DataFrame(dict(force_pN=f,extension_nm=x,mass_0=u,mass_F=v,
                        multiplier=w,label=h,perturbation_kJmol=-RT*np.log(w))))
    out('S8_profile_witness',pd.concat(objects,ignore_index=True))
    table=out('S8_profile_sensitivity_threshold',rows)
    dump('profile_robustness',dict(zero_force_occupancy=P,max_absolute_independent_LP_error=max(lp),
        nominal_gain_nM=10.,energy_units='kJ/mol',tests=len(rows)))
    print(table[['subdivision','force_pN','threshold_nM','minimum_span_kJmol']].to_string(index=False))
if __name__=='__main__':run()
