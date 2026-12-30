"""Post hoc descriptive checks, no prediction changes. Independently construct geometric diagnostics."""
from analysis19 import *
def run():
    frames,traj,dips,stats=loadall()
    events=[];profiles=[];diag=[]
    # Equalize the unweighted response column lengths before the SVD.
    for j,n,model in keys():
        k=j,n,model
        M,D,T,N,W,phase=frames[k]
        alpha=centres.iloc[j].alpha
        A=np.sqrt(1-alpha*alpha)*T;B=alpha*N
        u=T/norm(T)[:,None];v=N/norm(N)[:,None]
        length1=norm(A);length2=norm(B)
        balance=(length1-length2)/(length1+length2)
        angle=norm(u+v)*np.sqrt(length1*length2)/(length1+length2)
        rho=np.hypot(balance,angle)
        assert abs(rho-norm(A+B)/(length1+length2)).max()<1e-12
        projT=np.sum(T*phase,axis=1);projN=np.sum(N*phase,axis=1)
        profiles.append(pd.DataFrame(dict(**ident(*k),edge=1720+np.arange(0,5121,16)/256,G=norm(D)[::16],rho=rho[::16],signed_length=balance[::16],angle_term=angle[::16],
                    Tphase=(projT/norm(T))[::16],Nphase=(projN/norm(N))[::16],local_weight=(-np.sum(T*N,axis=1)/norm(N)**2)[::16])))
        for window,z in windows.items():
            L=length(T[z]);H=length(N[z]);U=T[z].reshape(-1)/L;V=N[z].reshape(-1)/H
            sv=np.linalg.svd(np.column_stack([U,V]),compute_uv=False)
            phaseWeight=-dot(projT[z],projN[z])/dot(projN[z],projN[z]) if dot(projN[z],projN[z])>1.e-24 else np.nan
            diag.append(dict(**ident(*k),window=window,normalized_sigma=sv[1]/sv[0],response_amplitude_ratio=length(A[z])/length(B[z]),
                fit=fit(T[z],N[z]),fit_phase=phaseWeight,phase_sign=dot(projT[z],projN[z])/L/H,dot_normalized=dot(U,V)))
        for rate in [64,256]:
            step=256//rate
            for name,s in [('near',rho<=.02),('phase',np.minimum((projT/norm(T))**2,(projN/norm(N))**2)>=.90),
                            ('both',(rho<=.02)&(np.minimum((projT/norm(T))**2,(projN/norm(N))**2)>=.90))]:
                a=s[::step];enter=np.flatnonzero(a);fails=np.flatnonzero(~a)
                events.append(dict(**ident(*k),rate=rate,criterion=name,first=1720+enter[0]/rate if len(enter)else np.nan,from_last=1720+(fails[-1]+1)/rate if len(fails) and a[-1] else np.nan,
                                   fraction=a[1:].mean(),episodes=int((~a[:-1]&a[1:]).sum())+int(a[0])))
    save('supplement/orientation',diag);save('supplement/timings',events)
    save('supplement/profiles',pd.concat(profiles))
if __name__=='__main__':run()
