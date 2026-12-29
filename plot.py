import numpy as np
import matplotlib.pyplot as plt
h,c=[np.genfromtxt(n+'.csv',delimiter=',',skip_header=1) for n in ('isotropic','channel')]
c=c[(c[:,0]>=200)&(c[:,0]<=650)]
fig,axes=plt.subplots(1,3,figsize=(10,3.45))
for i,ax in enumerate(axes):
    rr=np.linspace(140,160,101)
    a,b=h[:2,i+2]
    ax.plot(rr,a*(b/a)**(np.log(rr/140)/np.log(240/140)),color='#24628c',label='HIT interpolation')
    ax.scatter([140],[a],color='#24628c')
    ax.scatter(c[:,1],c[:,i+2],color='#ac441d',marker='s',label='Channel DNS')
    for row in c:
        ax.annotate(str(round(row[0])),(row[1],row[i+2]),xytext=(0,-15 if i==2 else 8),textcoords='offset points',ha='center',bbox=dict(facecolor='white',edgecolor='none',pad=.3),fontsize=9,color='#963d19')
    ax.set_title(r'$I_%s/I_1$'%(i+2))
    ax.spines[['top','right']].set_visible(False)
    ax.set_xlabel(r'$Re_\lambda$')
    ax.set_xticks([140,145,150,155,160])
    ax.margins(y=.25)
    ax.grid(axis='y',alpha=.2)
fig.legend(*axes[0].get_legend_handles_labels(),ncol=2,loc='lower center',frameon=False)
fig.suptitle('Channel samples labelled by wall distance $y^+$',fontsize=13)
fig.tight_layout(rect=[0,.09,1,1])
fig.savefig('comparison.png',dpi=145)
