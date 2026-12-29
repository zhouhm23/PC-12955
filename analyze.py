"""PC-12955 descriptive comparison. All sampling windows and diagnostics in experiment.txt."""
from pathlib import Path
import numpy as np
import csv
def read(f): return np.genfromtxt(f+'.csv',delimiter=',',names=True)
def reduce(d,nu,G,full=False):
    m={k:d[k].mean() for k in d.dtype.names}
    out={'Re':m['u2']/nu/np.sqrt(m['a2']),'F':m['I1']/m['X']**2,
         'F11':m['a4']/m['a2']**2,'Gt':G/np.sqrt(2*m['X']),'div':np.sqrt(m['div2']/m['Z'])}
    I=np.array([m['I'+str(i)] for i in range(1,5)])
    a,b,c=R=I[1:]/I[0]
    out.update(R2=a,R3=b,R4=c,g=b/a,V=c-a*a,D=1-a+c/4)
    assert abs(out['D']-m['Q2']/I[0])<1e-5
    for name,pref,Q in [('direct','b','dQdirect')]+([('net','dI','dQtotal')] if full else []):
        t=np.array([m[pref+str(i)] for i in range(1,5)])
        assert abs((t[0]-t[1]+t[3]/4-m[Q])/I[0])<1.e-5
        # d log(I) per unit mean strain and its contrast against the denominator
        rate=t/I/G
        out.update({name+str(i+1):x for i,x in enumerate(rate)})
        for n,v in enumerate(rate[1:]-rate[0],2):
            out[name+'R'+str(n)]=v
        out[name+'g']=rate[2]-rate[1]
        out[name+'V']=(c*(rate[3]-rate[0])-2*a*a*(rate[1]-rate[0]))/out['V']
    return out
def blocks(d,nu,G,full,n):
    a=reduce(d,nu,G,full)
    b=[reduce(q,nu,G,full) for q in np.split(d,n)]
    return a,{k:np.std([x[k] for x in b],ddof=1)/np.sqrt(n) for k in a},b
def printrow(label,a,keys):
    print(label,' '.join(f'{k}={a[k]:.5f}' for k in keys.split()))
def summarize(label,rows):
    a,e,b=rows
    keys='Re F F11 Gt div R2 R3 R4 g V'
    printrow(label,a,keys)
    printrow('block scatter/sqrt(n)',e,keys)
    for name in ['direct','net']:
        if name+'1' in a:
            keys=' '.join(name+i for i in ('1','2','3','4','R2','R3','R4','g','V'))
            printrow('log rates',a,keys)
            printrow('scatter/sqrt(n)',e,keys)
    return a
def run(label,N,nu):
    d=read(label)
    assert np.allclose(d['t'],np.arange(0,32.01,.25)) and np.allclose(d['s'],(d['t']+.5)%1-.5)
    v=d[32:]
    q=v[:-1]
    assert np.isfinite(d.view('f8')).all()
    a,e,b=blocks(q,nu,1.,True,6)
    err=np.trapz(v['P']+v['input']-v['eps'],v['t'])-(v['E'][-1]-v['E'][0])
    denom=np.trapz(v['eps'],v['t'])
    print(label,'kinetic closure / dissipation %.5f'% (err/denom),'nominal keta min/mean %.4f %.4f'%((N/3)*(nu**3/q['eps'].max())**.25,(N/3)*(nu**3/q['eps'].mean())**.25))
    print('E, production, input, dissipation',*[round(q[k].mean(),5) for k in ['E','P','input','eps']])
    for i,bb in enumerate(b):printrow('block '+str(i),bb,'Re F R2 R3 R4 netR2 netR3 netR4')
    return a,e,b
def chan():
    t=read('jhtdb')
    out={}
    for r in (127,191,255,383,511):
        q=t[t['nominal']==r]
        variants=[]
        for j in range(3):
            d=q[q['code']==j]
            assert np.allclose(d['t'],np.arange(2.5,21,2))
            variants.append(blocks(d,5.e-5,d['G'].mean(),False,10))
        out[r]=variants[0]
        summarize('Channel '+str(r),variants[0])
        for i in (1,2):printrow('variant '+str(i),variants[i][0],'R2 R3 R4 directR2 directR3 directR4')
    return out
def interpolate(x,xs,ys):
    assert np.all(np.diff(xs)>0)
    if not xs[0]<=x<=xs[-1]:return np.full(3,np.nan)
    return np.exp([np.interp(np.log(x),np.log(xs),np.log(y)) for y in np.array(ys).T])
def ratios(a):return np.array([a[k] for k in ('R2','R3','R4')])
def compare(s):
    hit=read('isotropic')
    H=np.array([ratios(i) for i in hit])
    channel=read('channel')[-10:]
    F=read('flatness')['F']
    A=read('hitflat')['F']
    print('Matched values, ordered as R2 R3 R4')
    for i in (1,2,3,4,5):
        c=channel[i]
        re=c['Re']
        a=ratios(c)
        h=interpolate(re,hit['Re'],H)
        f=interpolate(F[i],A,H)
        b=interpolate(re,[d['Re'] for d in s],[ratios(d) for d in s])
        print('y %.2f Re %.2f F %.4f'%(c['yplus'],re,F[i]),'channel',a.round(5),'HIT(Re)',h.round(5),'HIT(F)',f.round(5),'HST(Re)',b.round(5))
        print('percent vs HIT(Re), HIT(F), HST(Re)',*[np.round(100*(a/q-1),3) for q in (h,f,b)])
if __name__=='__main__':
    shear=[]
    for label,N,nu in [('hst144',144,.0055),('hst192',192,.0055),('fine192',192,.00425)]:
        if not Path(label+'.csv').exists() or len(read(label))<129:continue
        a=summarize(label,run(label,N,nu))
        if N==192:shear.append(a)
    if Path('jhtdb.csv').exists():chan()
    if len(shear)==2:compare(shear)


