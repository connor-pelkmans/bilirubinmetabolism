import numpy as np, pandas as pd, harness as H
from scipy.stats import spearmanr
N=600; S=500
rows=[]
for v in np.geomspace(3.79,91.76,6):
    for km in np.geomspace(1.01,24.39,6):
        for var in ('base','damp','fix'):
            r=H.run(var,n=N,settle=S,vmax_mrp3=v,km_mrp3=km)
            r['turn']=v/km; rows.append(r)
d=pd.DataFrame(rows); d.to_csv('sweep.csv',index=False)
print('variant   n   bal: min      med      max   | rho(bal,MRP3 turnover) | >5%% | one-sided')
for var,g in d.groupby('variant'):
    rho=spearmanr(g.turn,g.bal)[0]
    print(f'{var:7s} {len(g):3d}   {g.bal.min():+8.4f} {g.bal.median():+8.4f} {g.bal.max():+8.4f} |  {rho:+.3f}  | {(g.bal.abs()>5).sum():3d}  | {"yes" if (g.bal>0).all() or (g.bal<0).all() else "no"}')
