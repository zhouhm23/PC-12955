"""PC-12955. Extract published vector coordinates with PyMuPDF 1.28.0."""
import hashlib
from pathlib import Path
import fitz
import numpy as np
import requests
base='https://www.cambridge.org/core/services/aop-cambridge-core/content/view/'
def source(name,path,sha):
    f=Path(name+'.pdf')
    if not f.exists() and (Path('..')/f).exists():
        f=Path('..')/f
    if not f.exists():
        r=requests.get(base+path,timeout=90)
        r.raise_for_status()
        f.write_bytes(r.content)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=sha:
        raise ValueError('Check publisher PDF version and drawing indices: '+name)
    return fitz.open(f)
d=source('review','83110A5131F55CF9B890415703AA7770/S0022112026114943a.pdf/div-class-title-turbulence-intermittency-and-velocity-gradients-div.pdf',
'd142d87038edb50a1e13fdb0e94c5c41796076eee3428bfe814a072c63e528f7')
t=source('shear','099DC1792A7D0021DFDC2D0764F1FC70/S0022112016005292a.pdf/div-class-title-small-scale-anisotropy-in-turbulent-boundary-layers-div.pdf',
'e30bb5cf977572c0f3e978b0cc7f283e64a1c9beFA83f1154031b80378f87f5a'.lower())
g=d[37].get_drawings()
def y(i):
 r=g[i]['rect']
 return (r.y0+r.y1)/2
ticks=np.arange(14,3,-2)
coef=np.polyfit(list(map(y,range(67,73))),np.log(ticks),1)
def val(i):return np.exp(np.polyval(coef,y(i)))
R=np.array([140,240,390,650,1300])
A=np.array(list(map(val,range(81,86))))
B=np.array(list(map(val,range(90,85,-1))))
H=np.array([.410,.549,.670,.853,1.153])
W=np.array([.146,.180,.216,.269,.360])
C=B-6*H
def curve(p,i,j,xmax):
 g=t[p].get_drawings()
 x0,y0,x1,y1=g[j]['rect']
 a=g[i]['items']
 pts=np.array([a[0][1]]+[b[-1] for b in a])
 return (pts[:,0]-x0)*1000/(x1-x0),(y1-pts[:,1])*xmax/(y1-y0)
x,r=curve(4,280,256,200)
z,m=curve(12,421,389,8)
q=curve(12,462,389,8)[1]
v=curve(12,483,389,8)[1]
assert max(abs(np.polyval(coef,list(map(y,range(67,73))))-np.log(ticks)))<.0001
assert max(abs(x-z))<.02
assert len(x)==20
for i in (462,483):
    assert max(abs(curve(12,i,389,8)[0]-z))<.02
assert all(str(round(float(h),3)) in d[55].get_text() for h in np.r_[W,H])
hit=np.column_stack((2*C/A,4*W/A,4*B/A))
ch=np.column_stack((m/3,q/10,v))
def features(mat):
    a,b,c=mat.T
    return np.column_stack((a,b,c,b/a,c-a*a,1-a+c/4))
def output(name,u,mat):
    np.savetxt(name+'.csv',np.column_stack((u,features(mat))),delimiter=',',
               header='yplus,Re,R2,R3,R4,g,residual,D',comments='',fmt='%.8f')
output('channel',(np.column_stack((z,r))),ch)
output('isotropic',np.column_stack((R*np.nan,R)),hit)
def report(label,u):
    print(label,np.round(u,6))
report('axis log slope and intercept',coef)
report('HIT moments [Sigma2 Omega2 SigmaOmega]',np.column_stack((A,B,C)))
report('HIT',features(hit))
report('HIT log slopes',np.polyfit(np.log(R),np.log(hit),1)[0])
i,j,k=np.flatnonzero((z>=200)&(z<=650))
report('plateau',np.column_stack((z,r,features(ch)))[[i,j,k]])
def match(rr):
    f=np.log(rr/R[0])/np.log(R[1]/R[0])
    return hit[0]*(hit[1]/hit[0])**f
for l in (i,j,k):
    report('matched HIT',match(r[l]))
    report('channel offset %',100*(ch[l]/match(r[l])-1))
def change(lo,hi):
    delta=features(np.array([lo,hi]))
    a,b,c,g,res,D=delta[1]-delta[0]
    report('delta [R2 R3 R4 g residual D]',delta[1]-delta[0])
    report('residual fraction, 4D fraction',[res/c,4*D/c])
change(hit[0],hit[-1])
change(ch[i],ch[k])
report('HIT predicted change',match(r[k])-match(r[i]))
w=(r[k]-r[i])/(r[j]-r[i])
report('equal Re interpolation [weight, R2 R3 R4]',np.r_[w,(1-w)*ch[i]+w*ch[j]])
# Per-coordinate perturbation, assuming fixed axes
for err in (.05,.1):
    e=np.exp(abs(coef[0])*err)
    for s in (-1,1):
        a=A*e**(-s)
        b=B*e**s
        h=H-s*.0005
        u=W+s*.0005
        report(f'HIT endpoint bounds {err} {s}',np.column_stack((2*(b-6*h)/a,4*u/a,4*b/a))[[0,-1]])
    report('channel absolute errors',np.r_[err*200/108.536,err*8/110.469/np.array([3,10,1])])
# Independent local algebra test for the direct mean shear term
rng=np.random.default_rng(12955)
for _ in range(1000):
    a=rng.normal(size=(3,3))
    a-=np.eye(3)*a.trace()/3
    M=np.zeros((3,3))
    M[0,1]=rng.normal()
    L=-M@a-a@M
    Q=(a@a).trace()
    S=(a+a.T)/2
    om=np.array([a[2,1]-a[1,2],a[0,2]-a[2,0],a[1,0]-a[0,1]])
    assert np.isclose(Q,(S@S).trace()-om@om/2)
    assert np.isclose(4*Q*(a@L).trace(),-8*M[0,1]*Q*(a@a)[1,0])
print('algebra checks passed')
report('minimum monotone errors [increasing,decreasing]',[(v[k]-v[j])/2,(v[j]-v[i])/2])
report('fraction explained by HIT interpolation',(match(r[k])[-1]-match(r[i])[-1])/(v[k]-v[i]))
report('required vs HIT log slopes',[np.log(v[k]/v[i])/np.log(r[k]/r[i]),np.log(hit[1,2]/hit[0,2])/np.log(240/140)])
report('HIT delta g relative',features(hit)[-1,3]/features(hit)[0,3]-1)
report('relative plateau changes',ch[k]/ch[i]-1)
report('fraction of R4 HIT change below 240',(hit[1,2]-hit[0,2])/(hit[-1,2]-hit[0,2]))
# F = <X^2>/<X>^2 using common samples on the two logarithmic plots
def logcurve(page,index,tickids,labels):
    plots=t[page].get_drawings()
    tick_y=[plots[n]['rect'].y0 for n in tickids]
    fit=np.polyfit(tick_y,labels,1)
    assert np.max(abs(np.polyval(fit,tick_y)-labels))<.002
    pts=plots[index]['items']
    return 10**np.polyval(fit,[p[-1].y for p in pts][-10:]),fit[0]
Xmean,dx=logcurve(10,129,[65,83,103],[-3,-2,-1])
X2,dx2=logcurve(12,242,[70,78,82,102,122,142,162,182,202],np.arange(-7,2))
for col,idx,factor in [(m,283,3),(q,324,10),(v,345,1)]:
    M,_=logcurve(12,idx,[70,78,82,102,122,142,162,182,202],np.arange(-7,2))
    report('cross check absolute R error',max(abs(M/X2-col[-10:]/factor)))
F=X2/Xmean**2
report('channel y F',np.column_stack((z[-10:],F)))
report('channel flatness factor for 0.10pt',10**(.10*(abs(dx2)+2*abs(dx))))
np.savetxt('flatness.csv',np.column_stack((z[-10:],Xmean,X2,F)),header='yplus,Xmean,X2mean,F',comments='',delimiter=',',fmt='%.10g')
np.savetxt('hitflat.csv',np.column_stack((R,A)),header='Re,F',comments='',delimiter=',',fmt='%.10g')
