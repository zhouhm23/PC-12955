"""Kelvin Fourier modes, rotational form, SSP RK3. Run from this folder."""
from gpu import cp as c
import numpy as np
import time,sys,os
from pathlib import Path
import argparse
fft=lambda u:c.fft.rfftn(u,axes=(-3,-2,-1))
inv=lambda u:c.fft.irfftn(u,axes=(-3,-2,-1))
prepare=c.ElementwiseKernel(
'complex64 a, complex64 b, complex64 d, float32 x, float32 j, float32 z, float32 s, float32 cut',
'complex64 p, complex64 q, complex64 r, complex64 l, complex64 m, complex64 n',
'''
float y=j-s*x, h=x*x+y*y+z*z;
if(h==0 || fabsf(x)>=cut || fabsf(y)>=cut || z>=cut){
 p=q=r=l=m=n=complex<float>(0,0);
}else{
 complex<float> f=(x*a+y*b+z*d)/h;
 p=a-x*f; q=b-y*f; r=d-z*f;
 complex<float> ii(0,1);
 l=ii*(y*r-z*q); m=ii*(z*p-x*r); n=ii*(x*q-y*p);
}
''','prep')
cross=c.ElementwiseKernel('float32 a,float32 b,float32 d,float32 p,float32 q,float32 r',
'float32 l,float32 m,float32 n','l=b*r-d*q; m=d*p-a*r; n=a*q-b*p;','crossuw')
advance=c.ElementwiseKernel(
'complex64 a,complex64 b,complex64 d,complex64 l,complex64 m,complex64 n,complex64 u,complex64 v,complex64 w,complex64 e,complex64 f0,complex64 g0,float32 x,float32 j,float32 z,float32 s,float32 cut,float32 nu,float32 G,float32 dt,float32 t,float32 alpha',
'complex64 p,complex64 q,complex64 r',
'''
float y=j-s*x, h=x*x+y*y+z*z;
if(h==0 || fabsf(x)>=cut || fabsf(y)>=cut || z>=cut){
 p=q=r=complex<float>(0,0);
}else{
 complex<float> f=(x*l+y*m+z*n-2.f*G*x*b)/h;
 float k=(h<=4.01f?alpha:0.f)-nu*h;
 p=(1.f-t)*u+t*(e+dt*(l-x*f-G*b+k*a));
 q=(1.f-t)*v+t*(f0+dt*(m-y*f+k*b));
 r=(1.f-t)*w+t*(g0+dt*(n-z*f+k*d));
}
''','kelvin')
def grid(N):
    X=c.asarray(np.fft.fftfreq(N,1/N).round(),dtype='f')
    return X[:,None,None],X[None,:,None],c.arange(N//2+1,dtype='f')[None,None,:]
def shift(U):
    N=U.shape[1]
    x=c.arange(N)[:,None]
    j=c.arange(N)[None,:]
    return U[:,x,(j+x)%N,:].copy()
def lift(U):
    N=U.shape[1]
    M=4*N//3 if N%3==0 else 3*N//2
    g=c.zeros((3,M,M,M//2+1),dtype='F')
    for a in (slice(0,N//2),slice(-N//2,None)):
        for b in (slice(0,N//2),slice(-N//2,None)):
            g[:,a,b,:N//2+1]=U[:,a,b,:]*(M/N)**3
    return g
def stats(U,s,G,nu,alpha,pad=True):
    N=U.shape[1]
    x,j,z=grid(N)
    y=j-s*x
    h=x*x+y*y+z*z
    F=inv(U*(h<=4.01)*alpha)
    u=inv(U)
    mean=lambda a:c.mean(a,dtype='d')
    E=mean(sum(b*b for b in u))*.5
    inp=mean(sum(a*b for a,b in zip(F,u)))
    P=-G*mean(u[0]*u[1])
    if pad: U=lift(U)
    x,j,z=grid(U.shape[1])
    y=j-s*x
    h=c.maximum(x*x+y*y+z*z,1e-10)
    K=(x,y,z)
    # Four-factor cubature. Physical ky adds without wrap once kx sums to zero.
    M=U.shape[1]
    A=c.empty((3,3,M,M,M),dtype='f')
    L=c.empty_like(A)
    for jj,k in enumerate(K):
        A[:,jj]=inv(1j*k*U)
        for ii in range(jj+1):
            L[ii,jj]=inv(1j*k*(2*G*x*U[1]/h)*K[ii])
            if ii!=jj: L[jj,ii]=L[ii,jj]
    def chunk(a,l):
        return evaluate(a,l,E,P,inp,nu,mean(u[0]**2),G)
    return np.mean([chunk(a,l) for a,l in zip(c.split(A,8,axis=2),c.split(L,8,axis=2))],axis=0)
def evaluate(A,L,E,P,inp,nu,u2,G):
    mean=lambda a:c.mean(a,dtype='d')
    L[0]-=G*A[1]
    L[:,1]-=G*A[:,0]
    def split(B):
        S=(B+B.swapaxes(0,1))*.5
        W=c.stack([B[2,1]-B[1,2],B[0,2]-B[2,0],B[1,0]-B[0,1]])
        return S,W
    dot=lambda a,b:sum(i*j for i,j in zip(a,b))
    mv=lambda a,b:c.stack([dot(i,b) for i in a])
    S,w=split(A)
    T,dw=split(L)
    X=sum(dot(a,a) for a in S)
    Z=dot(w,w)
    sw=mv(S,w)
    Y=dot(sw,sw)
    dX=2*sum(dot(a,b) for a,b in zip(S,T))
    dZ=2*dot(w,dw)
    dY=2*dot(sw,mv(T,w)+mv(S,dw))
    Q=X-Z/2
    div=A[0,0]+A[1,1]+A[2,2]
    vals=[E,P,inp,nu*mean(Z),u2,mean(A[0,0]**2),mean(A[0,0]**4),
      mean(div**2),mean(X),mean(Z),mean(X*X),mean(X*Z),mean(Y),mean(Z*Z),
      mean(2*X*dX),mean(dX*Z+X*dZ),mean(dY),mean(2*Z*dZ),
      -8*G*mean(Q*dot(A[1],A[:,0])),mean(2*Q*(dX-dZ/2)),
      mean((A[0,1]+A[1,0])**2),mean(Q**2)]
    # Direct shear alone
    T0=c.zeros_like(A)
    T0[0]=-G*A[1]
    T0[:,1]-=G*A[:,0]
    T,dw=split(T0)
    dX=2*sum(dot(a,b) for a,b in zip(S,T))
    dZ=2*dot(w,dw)
    dY=2*dot(sw,mv(T,w)+mv(S,dw))
    vals+=[mean(2*X*dX),mean(dX*Z+X*dZ),mean(dY),mean(2*Z*dZ)]
    return c.asnumpy(c.stack(vals))
names='t,s,alpha,E,P,input,eps,u2,a2,a4,div2,X,Z,I1,I2,I3,I4,dI1,dI2,dI3,dI4,dQdirect,dQtotal,shear2,Q2,b1,b2,b3,b4'
def run(N,G,nu,dt,steps,every,seed,out):
    x,j,z=grid(N)
    cut=N/3
    # Identical energy-containing modes for every N >= 48.
    n0=min(N,48)
    v0=np.random.default_rng(seed).normal(size=(3,n0,n0,n0)).astype('f')
    v=np.zeros((3,N,N,N),dtype='f')
    modes=np.fft.rfftn(v0,axes=(1,2,3)).astype('complex64')
    U=c.zeros((3,N,N,N//2+1),dtype='F')
    for a in (slice(0,n0//2),slice(-n0//2+1,None)):
        for b in (slice(0,n0//2),slice(-n0//2+1,None)):
            U[:,a,b,:n0//2]=c.asarray(modes[:,a,b,:n0//2])*(N/n0)**3
    U*=c.exp(-(x*x+j*j+z*z)/10)
    buff=c.empty((6,*U.shape[1:]),dtype='F')
    prod=c.empty_like(c.asarray(v))
    def prep(U,s):
        prepare(*U,x,j,z,s,cut,*buff)
    prep(U,0.)
    U=buff[:3].copy()
    U*=.8/c.sqrt(c.mean(inv(U)**2))
    del v
    start=time.time()
    period=round(1/(G*dt)) if G else 0
    assert not G or abs(period*G*dt-1)<1e-7
    outfile=Path(out+'.csv')
    with outfile.open('x') as f:
        print(names,file=f)
        for step in range(steps+1):
            s=((step+period//2)%period-period//2)/period if G else 0.
            if period and step%period==period//2: U=shift(U)
            prep(U,s)
            U[:]=buff[:3]
            if step%5==0:
                u=inv(U)
                E=float(c.mean(u*u))*1.5
                alpha=.18+1.2*(.96-E)
                if not .05<E<3: raise ValueError(E)
            if step%every==0:
                row=stats(U,s,G,nu,alpha)
                print(','.join('%.10g'%n for n in [step*dt,s,alpha,*row]),file=f,flush=True)
                re=row[4]/nu/np.sqrt(row[5])
                km=cut*(nu**3/row[3])**.25
                print('%6.2f E%.3f P%.3f in%.3f eps%.3f R%.1f keta%.2f div%.1e maxC%.2f %.1fs'%(
                    step*dt,*row[:4],re,km,row[7],float(c.max(c.sum(abs(u),axis=0)))*dt*N/(2*np.pi),time.time()-start),flush=True)
            if step==steps: break
            V=U
            for frac,t in [(0.,1.),(1.,.25),(.5,2/3)]:
                st=s+G*dt*frac
                if frac: prep(V,st)
                physical=inv(buff)
                cross(*physical,*prod)
                rhs=fft(prod)
                previous,V=V,c.empty_like(U)
                advance(*buff[:3],*rhs,*U,*previous,x,j,z,st,cut,nu,G,dt,t,alpha,*V)
            U=V
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k,v in dict(N=96,G=1.,nu=.006,dt=.01,steps=2000,every=50,seed=43,out='test').items():
        a.add_argument('--'+k,type=type(v),default=v)
    run(**vars(a.parse_args()))

