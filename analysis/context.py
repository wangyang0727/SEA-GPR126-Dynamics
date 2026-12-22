"""Contact screen on 6V55 chain A and boundary sensitivity in a larger elastic network."""
from common import I,O,read,out,dump,verified,np,pd
from structure import atoms,groups,vector
from scipy.spatial.distance import cdist
from scipy.linalg import eigh

def chain():
    a={};names={}
    for l in (I/'6V55.pdb').read_text(encoding='ascii').splitlines():
        if l[:6]!='ATOM  ' or l[21]!='A' or l[16] not in (' ','A') or l[76:78].strip()=='H':continue
        n=int(l[22:26])
        a[n,l[12:16].strip()]=np.array([float(l[k:k+8]) for k in (30,38,46)])/10.
        names[n]=l[17:20].strip()
    assert names[405]=='ARG' and names[551]=='TYR'
    return a,names
def contacts(a,names):
    X=[k for k in a if 400<=k[0]<=504]
    Y=[k for k in a if k[0]>=510]
    Xd=np.array([a[k] for k in X]);Yd=np.array([a[k] for k in Y])
    D=cdist(Xd,Yd)
    pr=[]
    for i,j in zip(*np.where(D<=.50)):
        u,p=X[i];v,q=Y[j]
        pr.append(dict(i=u,res_i=names[u],atom_i=p,j=v,res_j=names[v],atom_j=q,min_distance_nm=D[i,j]))
    tb=pd.DataFrame(pr).sort_values('min_distance_nm').drop_duplicates(['i','j'])
    out('F2_flanking_contacts',tb)
    aa=[dict(residue=n,resname=names[n],x_nm=x[0],y_nm=x[1],z_nm=x[2]) for (n,p),x in a.items() if p=='CA']
    out('F2_ectodomain_trace',aa)
    out('F2_contact_atoms',[dict(residue=n,atom=p,resname=names[n],x_nm=x[0],y_nm=x[1],z_nm=x[2]) for (n,p),x in a.items() if n in [405,503,551]])
    return {str(k):dict(pairs=len(d),nsea=len(set(d.i)),adjacent_residues=sorted(set(d.j)),
               overlap_with_strand_pairs=sorted(set(d.i)&{405,407,409,411,496,498,499,501,503}))
            for k in (.35,.4,.45,.5) for d in [tb[tb.min_distance_nm<=k]]}
def embedded(a):
    pairs=pd.read_csv(O/'F2_backbone_screen.csv').query('selected==1')
    controls=[]
    for mod in range(1,6):
        b,names=atoms(f'loop_model_{mod:02d}_capped.pdb')
        r=np.vstack([groups(b,400,504),groups(a,505,570)])
        for k in range(400,505):
            if (k,'CA') in a:assert np.linalg.norm(a[k,'CA']-r[k-400])<.00011
        C=np.array([vector(r,i,j) for i,j in zip(pairs.i,pairs.j)])
        bridge=np.array([vector(r,405,551),vector(r,442,548),vector(r,443,551)])
        for rc in (1.,1.2,1.5):
            i,j=np.where(np.triu(cdist(r,r)<=rc,1))
            D=np.zeros((len(i),len(r),3))
            uv=r[j]-r[i];uv/=np.linalg.norm(uv,axis=1)[:,None]
            D[np.arange(len(i)),i]=-uv;D[np.arange(len(i)),j]=uv
            D=D.reshape(len(i),-1);H=D.T@D
            ev,U=eigh(H);good=ev>1e-9*ev[-1]
            assert (~good).sum()==6 and ev.min()>-1e-8
            V=U[:,good]/np.sqrt(ev[good]);W=C@V;M=W@W.T
            W2=bridge@V
            for first in range(502,569):
                b=vector(r,[400,401,402],np.arange(first,first+3))
                v=b@V;var=v@v;cov=W@v
                frac=cov@np.linalg.solve(M,cov)/var
                b2=W2@v
                c=W2@W2.T
                scores=(D@(V@v))**2/var
                assert abs(scores.sum()-1)<1e-7
                direct=(i<3)&(j>=first-400)&(j<first-397)
                inter=(i<=104)&(j>=110)
                near=(i<3)|( ((i>=first-400)&(i<first-397)) | ((j>=first-400)&(j<first-397)) )
                assert not np.any((j<3)&(~near))
                # Re-solve after removing only springs joining the two loading groups.
                # Use an exact low-rank downdate of the network Green's function.
                u=V@v;Hd=D[direct]
                if len(Hd):
                    L=V@(V.T@Hd.T);small=np.eye(len(Hd))-Hd@L
                    assert np.linalg.eigvalsh(small).min()>1.e-10
                    J=np.linalg.solve(small,L.T@b)
                    ucut=u+L@J
                    M2=M+(C@L)@np.linalg.solve(small,L.T@C.T)
                    cov2=C@ucut
                    frac_cut=cov2@np.linalg.solve(M2,cov2)/(ucut@b)
                else:ucut=u;frac_cut=frac
                s2=(D@ucut)**2/(b@ucut);s2[direct]=0
                assert abs(s2.sum()-1)<1e-7 and np.linalg.norm((H@ucut-Hd.T@(Hd@ucut))-b)<1e-8
                centre_distance=np.linalg.norm(r[first-400:first-397].mean(0)-r[:3].mean(0))
                controls.append(dict(model=mod,rc_nm=rc,anchor_start=first,n_springs=len(i),
                    distance_nm=centre_distance,n_direct=int(direct.sum()),direct_energy=scores[direct].sum(),
                    no_anchor_edges=scores[inter&~near].sum(),interface_after_deletion=s2[inter].sum(),
                    fraction_shared_after_deletion=frac_cut,
                    reduced_compliance=var,fraction_shared=frac,bridge_R2=b2@np.linalg.solve(c,b2)/var,
                    R2_405_551=b2[0]**2/(var*c[0,0]),R2_405_503=cov[0]**2/(var*M[0,0]),
                    cross_interface_energy=scores[(i<=104)&(j>=110)].sum(),
                    interface_gap0=scores[(i<=104)&(j>=105)].sum(),
                    interface_gap10=scores[(i<=104)&(j>=115)].sum(),
                    interface_gap15=scores[(i<=104)&(j>=120)].sum()))
    c=out('S1_extended_network',controls)
    summary=c.drop(columns='model').groupby(['rc_nm','anchor_start'],as_index=False).median(numeric_only=True)
    out('F2_anchor_interface',summary)
    return {str(k):dict(R2_range=[d.fraction_shared.min(),d.fraction_shared.max()],
                       bridge_R2_range=[d.bridge_R2.min(),d.bridge_R2.max()],
                       median_reduced_compliance=d.reduced_compliance.median())
            for k,d in c.groupby('anchor_start') if k in (502,549,562,568)}
def metrics():
    d=pd.read_csv(O/'F2_pair_means.csv')
    for t in ['Q','fb','fa']:d['relative_'+t]=1-d[t+'_B']/d[t+'_A']
    out('S2_relative_changes',d)
    return dict(median_relative_gaps={t:d['relative_'+t].median() for t in ['Q','fb','fa']},
                smaller_beta_relative_at_nm=d.centre_nm[d.relative_fb<d.relative_fa].tolist())
if __name__=='__main__':
    verified()
    a,names=chain()
    sm=contacts(a,names)
    c=embedded(a)
    dump('context_summary',dict(distances=sm,networks=c,scaling=metrics()))
    print('Contact and flanking-network calculations passed.')

