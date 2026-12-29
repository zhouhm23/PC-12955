"""Tests for Kelvin modes, remap, nonlinear energy and four-moment response."""
import numpy as np
from shear_dns import c,grid,fft,inv,shift,prepare,advance,cross,stats
from baseline import stats as oldstats
N=24
x,j,z=grid(N)
s=.31
G=1.
nu=.005
buf=c.empty((6,N,N,N//2+1),dtype='F')
def project(u,s):
    prepare(*u,x,j,z,s,N/3,*buf)
    return buf[:3].copy()
def forward(u,s,G,dt,nu):
    u=project(u,s)
    prod=c.empty((3,N,N,N),dtype='f')
    cross(*inv(buf),*prod)
    out=c.empty_like(u)
    advance(*u,*fft(prod),*u,*u,x,j,z,s,N/3,nu,G,dt,1.,0.,*out)
    return project(out,s+G*dt)
def err(a,b):
    return np.max(abs(a-b))/max(1e-20,np.max(abs(a)))
u=fft(c.asarray(np.random.default_rng(2).normal(size=(3,N,N,N)),dtype='f'))
u=project(u,s)
row=stats(u,s,G,nu,.2)
old=oldstats(u,s,G,nu,.2)
assert np.allclose(row[:22],old,rtol=3e-5,atol=1.e-6)
print('padded cubature max relative discrepancy excluding divergence',max(abs(row[i]/old[i]-1) for i in range(22) if i!=7))
# Remap s=.5 to -.5, only retained wave numbers
u=project(u,.5)
a=stats(u,.5,G,nu,.2)
b=stats(shift(u),-.5,G,nu,.2)
print('remap relative discrepancy',err(a,b))
assert np.allclose(a,b,rtol=3.e-5,atol=1.e-6)
# Remove all modes close to the moving boundary
u=project(u*((x*x+j*j+z*z)<25),s)
row=stats(u,s,G,nu,0.)
def eval_step(g,dt):
    v=forward(u,s,g,dt,nu)
    return stats(v,s+g*dt,g,nu,0.)
def deriv(g,dt):
    return (eval_step(g,dt)-eval_step(g,-dt))/(2*dt)
der=deriv(G,.002)
nosh=deriv(0.,.002)
print('energy rate, budget',der[0],row[1]-row[3])
assert abs(der[0]-(row[1]-row[3]))<2.e-5
resp=(der-nosh)[10:14]
print('switch derivative numerical',resp,'analytic',row[14:18])
assert np.allclose(resp,row[14:18],rtol=.003,atol=.00001)
assert np.isclose(row[22]-row[23]+row[25]/4,row[18],rtol=2.e-5)
# Exact mode exp(i x) e_y at the start. In shear b(t) = 1/(1+t^2), a=t*b
u=c.zeros_like(u)
u[1,1,0,0]=u[1,-1,0,0]=N**3/2
def step(U,s,dt):
    V=U
    for frac,t in [(0.,1.),(1.,.25),(.5,2/3)]:
        st=s+frac*dt
        project(V,st)
        prod=c.empty((3,N,N,N),dtype='f')
        cross(*inv(buf),*prod)
        previous,V=V,c.empty_like(U)
        advance(*buf[:3],*fft(prod),*U,*previous,x,j,z,st,N/3,nu,1.,dt,t,0.,*V)
    return project(V,s+dt)
def solve(n):
    V=u.copy()
    h=1/n
    for i in range(n):
        V=step(V,(i+n//2)%n/n-.5,h)
        if i==n//2-1: V=shift(V)
    return c.asnumpy(V[:,1,-1,0])*2/N**3
exact=np.array([.5,.5,0])*np.exp(-nu*4/3)
errors=[err(exact,solve(n)) for n in (4,8,16)]
print('Kelvin mode endpoint relative errors',errors)
assert errors[-1]<1e-4 and errors[-1]<errors[0]/10
