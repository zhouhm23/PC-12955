"""Reduce public JHTDB gradient samples to per-time sufficient statistics."""
import numpy as np
from pathlib import Path
import sys
def reduce(A,G,correct):
    A=A.copy()
    A[...,0,1]-=G
    tr=lambda a:np.trace(a,axis1=-2,axis2=-1)
    div=tr(A)
    if correct:A-=div[...,None,None]*np.eye(3)/3
    def parts(B):
        return (B+B.swapaxes(-1,-2))/2,np.stack([B[...,2,1]-B[...,1,2],B[...,0,2]-B[...,2,0],B[...,1,0]-B[...,0,1]],-1)
    M=np.zeros((3,3))
    M[0,1]=G
    B=-M@A-A@M
    S,w=parts(A)
    T,dw=parts(B)
    dot=lambda a,b:np.sum(a*b,axis=-1)
    mv=lambda a,b:(a@b[...,None])[...,0]
    X=tr(S@S)
    Z=dot(w,w)
    Y=dot(mv(S,w),mv(S,w))
    dX=2*tr(S@T)
    dZ=2*dot(w,dw)
    dY=2*dot(mv(S,w),mv(T,w)+mv(S,dw))
    Q=X-Z/2
    direct=-8*G*Q*(A@A)[...,1,0]
    assert np.allclose(direct,2*Q*(dX-dZ/2))
    v=[A[...,0,0]**2,A[...,0,0]**4,div**2,X,Z,X*X,X*Z,Y,Z**2,
       2*X*dX,Z*dX+X*dZ,dY,2*Z*dZ,direct,Q**2]
    return np.stack([a.mean(axis=1) for a in v],-1)
def main(root,expected=10):
    arr=[]
    for t in np.arange(2.5,21,2):
        f=root/'fields'/f'block_GetVelocityGradient_{t}_28.csv'
        if not f.is_file():continue
        assert f.read_text().splitlines()[0]=='duxdx,duxdy,duxdz,duydx,duydy,duydz,duzdx,duzdy,duzdz'
        data=np.loadtxt(f,skiprows=1,delimiter=',')
        assert data.shape==(17640,9) and np.isfinite(data).all()
        arr.append((t,data.reshape(5,3528,3,3)))
    assert len(arr)>=expected
    times=np.array([t for t,_ in arr])
    a=np.stack([u for _,u in arr])
    y=np.loadtxt(root/'y.txt')
    profiles=np.loadtxt(root/'profiles.txt',skiprows=2)
    nu=5e-5
    out=[]
    for i,r in enumerate([127,191,255,383,511]):
        ix=np.argmin(abs(y+1-r/1000))
        yp,_,_,uu,_,_,_,tau=profiles[ix,:8]
        utau=nu*yp/(1+y[ix])
        G=tau*utau**2/nu
        data=a[:,i]
        emp=data[...,0,1].mean()
        for code,g,correct in [(0,G,True),(1,G,False),(2,emp,True)]:
            vals=reduce(data,g,correct)
            m=vals.mean(0)
            if code==0:
                print('y %.2f G %.4f (sample %.4f) Re %.2f F %.3f R'%(yp,G,emp,uu*utau**2/nu/m[0]**.5,m[5]/m[3]**2),m[6:9]/m[5])
            out.extend(np.column_stack((times,np.tile([code,r,yp,g,emp,uu*utau**2],(len(times),1)),vals)))
    if len(arr)==10:
        np.savetxt('jhtdb.csv',out,delimiter=',',comments='',fmt='%.12g',header='t,code,nominal,yp,G,empiricalG,u2,a2,a4,div2,X,Z,I1,I2,I3,I4,b1,b2,b3,b4,dQdirect,Q2')
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('.'))
