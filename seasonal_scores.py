import json, numpy as np, pandas as pd
from scipy.stats import norm
from scipy.optimize import brentq
d=pd.read_excel('20230630-DataCurahHujan.xlsx','Citeko').rename(columns={'NCEP-CSFv2':'NCEP-CFSv2'})
M=['NCEP-CFSv2','COLA-RSMAS-CCSM4','NASA-GEOSS2S','CanSIPS-IC3','GFDL-SPEAR']
F=d[M].values; y=d.Y.values; mon=pd.to_datetime(d.Date).dt.month.values
nb=json.load(open('BMA_Raftery_Citeko.ipynb'))
code=[''.join(c['source']) for c in nb['cells'] if c['cell_type']=='code']
g={'np':np,'pd':pd,'norm':norm,'brentq':brentq,'EM_TOL':np.sqrt(np.finfo(float).eps),'EM_MAXITER':100000}
for c in code:
    if c.lstrip().startswith('def '):
        try: exec(c,g)
        except NameError: pass
LAG=1; T=range(36+LAG,len(y))
res={}
for N in [12,24,36]:
    rows=[]
    for t in T:
        fit=g['fit_bma'](F[t-LAG-N:t-LAG],y[t-LAG-N:t-LAG]); f=F[t]
        rows.append(dict(t=t,m=mon[t],crps=g['crps_bma'](y[t],fit,f),raw=g['crps_ensemble'](y[t],f),
            pit=float(g['bma_cdf'](y[t],fit,f)),bias=np.sum(fit['w']*(fit['a']+fit['b']*f))-y[t],**{f'w{k}':fit['w'][k] for k in range(5)},sig=fit['sigma']))
    res[N]=pd.DataFrame(rows)
seas={'DJF':[12,1,2],'MAM':[3,4,5],'JJA':[6,7,8],'SON':[9,10,11]}
for N,r in res.items():
    print('== W',N,'mean crps',r.crps.mean().round(3),'raw',r.raw.mean().round(3))
    for s,ms in seas.items():
        q=r[r.m.isin(ms)]; print(f'  {s} n={len(q)} BMA {q.crps.mean():.2f} raw {q.raw.mean():.2f} CRPSS {100*(1-q.crps.mean()/q.raw.mean()):.2f}% coverage {100*q.pit.between(.05,.95).mean():.1f}% bias {q.bias.mean():.1f}')
    W=r[[f'w{k}' for k in range(5)]]
    print('  mean w', dict(zip(M,W.mean().round(3))))
    print('  share max w>0.9', round((W.max(1)>0.9).mean(),3), ' dominant counts', dict(zip(M,np.bincount(W.values.argmax(1),minlength=5))))
    print('  pit<0.05',round((r.pit<0.05).mean(),3),'pit>0.95',round((r.pit>0.95).mean(),3), 'sigma mean',round(r.sig.mean(),1))
    print('  months BMA better than raw', round((r.crps<r.raw).mean(),3))
