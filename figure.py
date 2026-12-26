"""Large-block edge profiles from the finite beta mixtures."""
from lower import row,verify,need
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
from scipy.special import betaincc
import matplotlib.pyplot as plt

d=json.loads(Path('witness.json').read_text())
_,_,peak,_=verify(d,False)
k,j,M=d['k'],d['j'],d['M']
a=M/(M+1)
b=(M-k)/((M+1)*(k+1))
def flux(z):
    _,terms,n=row(k,j,Q(1,2))
    return a-b*sum(float(t)*betaincc(j+i,n+1-j-i,z) for i,t in enumerate(terms))

need(abs(flux(d['z'][0]/d['z'][1])-float(peak))<1e-12)
fig,axes=plt.subplots(1,2,figsize=(11.5,4.35),gridspec_kw={'width_ratios':[1.35,1]})
fig.subplots_adjust(left=.085,right=.97,bottom=.185,top=.728,wspace=.28)
ink='#153950';teal='#00736A'; rust='#bd4f19'
fig.text(.043,.885,'Crossing flux at the edge of an occupied scale interval',size=18,color=ink,weight='bold')
fig.text(.044,.797,'Each panel shows the limiting normalized flux for a fixed window ratio as the interval expands in log scale.',size=11,color=ink)
for index,(ax,lo,hi) in enumerate(zip(axes,[2,7],[16,11])):
    u=np.linspace(lo,hi,601)
    ax.set_facecolor('#f1f6fa')
    ax.axhline(1,color=ink,ls='--',lw=1)
    ax.plot(u,flux(u/(1+u)),lw=2.5,color=teal)
    ax.axvline(112/13,color=rust,lw=1,alpha=.5)
    ax.scatter(112/13,float(peak),s=42,color=rust,zorder=10)
    ax.grid(color='white')
    ax.set_axisbelow(True)
    ax.set_xlim(lo,hi)
    ax.set_ylim((.972,1.004) if index==0 else (.9995,1.002))
    ax.ticklabel_format(useOffset=False)
    ax.set_xlabel('Energy window / upper scale of interval',color=ink,labelpad=7)
    ax.tick_params(length=0,color=ink,labelcolor=ink,pad=4)
    for side in ax.spines.values():side.set_visible(False)
    if index==0:ax.set_ylabel('Normalized crossing flux',color=ink,labelpad=7)
    else:
        ax.text(8.9,1.00165,'1.00152344…',color=rust,size=11,weight='bold')
        ax.text(9.03,1.00009,'Mean bound',color=ink,size=10)
fig.savefig('tail.png',dpi=185)
