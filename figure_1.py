import os; os.makedirs('figures', exist_ok=True)
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'savefig.dpi':600})
d=pd.read_excel('20230630-DataCurahHujan.xlsx','Citeko').rename(columns={'NCEP-CSFv2':'NCEP-CFSv2'})
d['m']=pd.to_datetime(d.Date).dt.month; g=d.groupby('m')
order=['NCEP-CFSv2','CanSIPS-IC3','COLA-RSMAS-CCSM4','GFDL-SPEAR','NASA-GEOSS2S']
fig,axs=plt.subplots(3,2,figsize=(6.8,7.2))
for ax,m,lab in zip(axs.flat,order,['(a)','(b)','(c)','(d)','(e)']):
    for col,name,c,fc in [('Y','Observed','#0000ee','#add8e6'),(m,m,'#ee1111','#ffb6c1')]:
        mu=g[col].mean(); ci=1.96*g[col].std()/np.sqrt(g[col].count())
        ax.fill_between(mu.index,mu-ci,mu+ci,color=fc,alpha=0.6,lw=0)
        ax.plot(mu.index,mu,color=c,lw=1.3,label=name)
    ax.set_xticks(range(1,13),['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'],fontsize=7.5); ax.set_ylim(0,550 if m!='NASA-GEOSS2S' else 900); ax.grid(color='0.92',lw=0.6)
    for sp in ['top','right']: ax.spines[sp].set_visible(False)
    ax.legend(frameon=False,fontsize=7.5,loc='upper center')
    ax.text(0.03,0.06,lab,transform=ax.transAxes,fontsize=11)
for ax in axs[:,0]: ax.set_ylabel('Rainfall (mm)')
axs[2,0].set_xlabel('Month'); axs[1,1].set_xlabel('Month'); axs[1,1].tick_params(labelbottom=True); axs[2,1].axis('off')
fig.tight_layout(); fig.savefig('figures/Fig1.png')
