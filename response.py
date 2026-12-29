from analyze import *
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
c=read('channel')[-10:][1:6]
h=read('isotropic')[:2]
j=read('jhtdb')
sj=[blocks(d,.00005,d['G'].mean(),False,10) for d in [j[(j['nominal']==y)&(j['code']==0)] for y in [127,191,255,383,511]]]
s=[blocks(read(name)[32:-1],nu,1,True,6) for name,nu in [('hst192',.0055),('fine192',.00425)]]
green='#117558'
red='#af4728'
blue='#215f91'
fig,axes=plt.subplots(2,3,figsize=(11,6.1))
for i in range(3):
 ax=axes[0,i]
 key='R'+str(i+2)
 x=np.linspace(140,170,60)
 ax.plot(x,[interpolate(re,h['Re'],[ratios(z) for z in h])[i] for re in x],color=blue)
 ax.scatter(h[0]['Re'],h[0][key],marker='o',color=blue,s=20)
 ax.plot(c['Re'],c[key],ls='none',marker='s',color=red,ms=5)
 ax.errorbar([q[0]['Re'] for q in s],[q[0][key] for q in s],xerr=[q[1]['Re'] for q in s],yerr=[q[1][key] for q in s],color=green,marker='D',ms=4,capsize=3)
 ax.set_xlabel(r'$Re_\lambda$')
 ax.set_title(r'$I_%d/I_1$'%(i+2),fontsize=14)
 ax.margins(x=.12,y=.18)
 ax=axes[1,i]
 rows=sj+s
 for p,col,offset,lab in [('direct',red,.10,'Direct'),('net',green,-.11,'With rapid pressure')]:
    b=[q for q in rows if p+key in q[0]]
    ax.errorbar([q[0][p+key] for q in b],np.arange(len(rows)-len(b),len(rows))+offset,xerr=[q[1][p+key] for q in b],color=col,fmt='o',capsize=2,ms=4,label=lab)
 ax.axvline(0,color='#61707a',lw=.85,ls='--')
 ax.set_yticks(range(7),['y⁺ 126','189','255','385','513','Box A','Box B'] if not i else [])
 ax.invert_yaxis()
 ax.set_xlabel(r'$c_%d$ per unit shear strain'%(i+2))
 ax.margins(x=.1,y=.13)
for a in axes.ravel():
 a.grid(axis='y',alpha=.22)
 a.spines[['top','right']].set_visible(False)
 a.tick_params(labelsize=9)
fig.legend([Line2D([],[],color=col,marker=mark,ls=ls,ms=5) for col,mark,ls in [(red,'s','none'),(blue,'o','-'),(green,'D','-')]],['Published channel','HIT interpolation','Simulated homogeneous shear'],loc='upper center',ncol=3,frameon=False)
fig.legend(*axes[1,0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
fig.tight_layout(rect=(0,.055,1,.94),h_pad=2)
fig.savefig('response.png',dpi=150)
