"""Make the figures from the measured likelihoods and verified bounds."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from likelihood import HERE

BLUE='#18538a'; RUST='#a34425';GREEN='#15705a';INK='#202a32'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':11,
        'axes.titlesize':12,'axes.titleweight':'bold','axes.titlelocation':'left',
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#75818a',
        'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
        'savefig.facecolor':'white','figure.facecolor':'white','axes.axisbelow':True})


def read(name):return json.loads((HERE/name).read_text())


def save(fig,name):
    fig.savefig(HERE/name,dpi=240,bbox_inches='tight',pad_inches=.13)
    plt.close(fig)


def ladder(s):
    a=s['ladder'];p=read('steps.json')['Pcal']
    fig,ax=plt.subplots(1,2,figsize=(10,4.0),layout='constrained')
    x,y=np.array(a['rd_profile']).T
    y-=s['unrestricted']['free'][1]
    ax[0].axvspan(145,150,color='#f4e1d8')
    ax[0].plot(x,y,color=BLUE,lw=2.1)
    ax[0].plot(145,s['unrestricted']['ruler_penalty'][0],'o',color=RUST,zorder=5)
    ax[0].annotate('145 Mpc',xy=(145,14.71),xytext=(-10,13),textcoords='offset points',ha='right')
    ax[0].set(xlabel='Sound horizon $r_d$ (Mpc)',ylabel='Increase in $\\chi^2$',xlim=(122,150),
              title='Unrestricted expansion history')
    vals=sorted({r['zstep']:r for r in p['scan']+p['steps']}.values(),key=lambda r:r['zstep'])
    xs=np.array([r['zstep'] for r in vals]);yy=np.array([r['chi2'] for r in vals])-p['long_ruler']['chi2']
    idx=xs<=.101
    ax[1].plot(xs[idx],yy[idx],color=BLUE,lw=2.0,label='Outer rate fitted')
    for r in p['steps']:
        ax[1].scatter(r['zstep'],r['chi2']-p['long_ruler']['chi2'],s=25,color=BLUE,zorder=4)
    fixed=s['fixed_outer_steps']['Pcal']
    fixed_z=[fixed['local_crossings'][str(n)] for n in (1,4)]+[r['zstep'] for r in fixed['steps']]
    fixed_cost=[1,4]+[r['change_from_smooth_67'] for r in fixed['steps']]
    ax[1].scatter(fixed_z,fixed_cost,s=34,marker='s',color=RUST,zorder=5,label='Outer rate fixed at 67')
    for delta in [1,4]:ax[1].axhline(delta,color='#89949b',lw=.8,ls=':')
    ax[1].set(xlabel='Step redshift',ylabel='$\\Delta\\chi^2$ from each smooth reference',xscale='log',yscale='log',
              title='Local step to $H_0=73$',xlim=(.00085,.115))
    ax[1].set_xticks([.001,.003,.01,.03,.1],['0.001','0.003','0.01','0.03','0.1'])
    ax[1].set_yticks([1,4,10,40,100],['1','4','10','40','100'])
    ax[1].legend(frameon=False,loc='upper left',fontsize=9)
    for a in ax:a.grid(axis='y',color='#dde3e7',lw=.65)
    save(fig,'distance_ladder.png')


def smooth(s):
    keys=list(s['smooth_lower']);x=np.array([float(k[1:].replace('p','.')) for k in keys])
    low=np.maximum([s['smooth_lower'][k]['lower_chi2'] for k in keys],s['unrestricted']['fixed'][0])
    high=[s['smooth_upper'][k]['upper_chi2'] for k in keys]
    fig,ax=plt.subplots(figsize=(7.1,4.3),layout='constrained')
    ax.vlines(x,low,high,color='#b5c4cb',lw=3)
    ax.scatter(x,low,marker='v',color=BLUE,s=39,zorder=4,label='Proved lower bound')
    ax.scatter(x,high,marker='^',color=RUST,s=39,zorder=4,label='Feasible upper bound')
    ax.axhline(s['unrestricted']['fixed'][0],color=GREEN,ls='--',lw=1.2,label='Unrestricted infimum')
    ax.set(xscale='log',xlabel='Bound $K$ on $|d\\ln H/dz|$ (per unit redshift)',
           ylabel='DESI + calibrated Pantheon+ $\\chi^2$',title='Expansion smoothness at $H_0\\geq73$ and $r_d\\geq145$ Mpc')
    ax.set_xticks(x,[f'{v:g}' for v in x]);ax.legend(frameon=False,loc='upper right',fontsize=9)
    ax.grid(axis='y',color='#dde3e7',lw=.65);save(fig,'smoothness_bounds.png')


def sky(s):
    rows=s['sky']['primary_rows'];cats=['Pshape','DES','Union','Pcal']
    labels=['Pantheon+','DES-Dovekie','Union3.1','Pantheon+SH0ES']
    fig,axes=plt.subplots(1,2,figsize=(11.4,4.6),layout='constrained',gridspec_kw={'width_ratios':[1,1.2]})
    ax=axes[0];pos=np.arange(len(cats))
    for family,name,mark,color,dy in [('LCDM','ΛCDM','o',INK,-.15),('CPL','CPL','s',BLUE,0.),
                                       ('canonical_CPL','Canonical CPL','^',RUST,.15)]:
        vals=[next(r['H0'] for r in rows if r['family']==family and r['fit_catalog']==c and r['fixed_H0'] is None) for c in cats]
        ax.scatter(vals,pos+dy,s=36,marker=mark,color=color,label=name,zorder=3)
    ax.set_yticks(pos,labels);ax.set_ylim(3.5,-.75);ax.grid(axis='x',color='#dde3e7',lw=.65)
    ax.set(xlabel='$H_0$ (km/s/Mpc)',title='Late-time fits');ax.legend(frameon=False,loc='upper center',
                  bbox_to_anchor=(.5,-.16),ncol=2,fontsize=8.5)
    order=['scalar','axion','fluid_EDE_CPL','Neff_CPL','Neff_YHe_CPL'];desc=['Axion scalar','Axion fluid','EDE fluid + CPL',
               'Radiation + CPL','Radiation + helium + CPL']
    ax=axes[1];pos=np.arange(len(order));comp=s['sky']['same_point_across_catalogs']
    for c,name,mark,color,dy in [('Pcal','Pantheon+SH0ES','o',BLUE,-.17),
                            ('DES','DES-Dovekie','s',RUST,0),('Union','Union3.1','^',GREEN,.17)]:
        ax.scatter([comp[f]['delta_LCDM'][c] for f in order],pos+dy,label=name,marker=mark,color=color,s=31,zorder=3)
    ax.axvline(0,color=INK,lw=1);ax.set_yticks(pos,desc);ax.set_ylim(4.55,-.7)
    ax.grid(axis='x',color='#dde3e7',lw=.65);ax.set(xlabel='$\\Delta\\chi^2$ from each catalog’s fitted ΛCDM',
                                       title='One $H_0=73$ point per family')
    ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.16),ncol=2,fontsize=8.5)
    save(fig,'sky_frontier.png')


if __name__=='__main__':
    summary=read('summary.json')
    ladder(summary);smooth(summary);sky(summary)
