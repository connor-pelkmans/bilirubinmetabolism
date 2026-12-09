import numpy as np, pandas as pd, harness as H
N=600; S=500
rows=[]
for v,km in [(3.79,1.01),(12.0,3.0),(30.0,8.0),(91.76,24.39)]:
    ref=H.run('ref',n=N,settle=S,n_sub=20,vmax_mrp3=v,km_mrp3=km)
    for var in ('base','fix'):
        r=H.run(var,n=N,settle=S,vmax_mrp3=v,km_mrp3=km)
        rows.append(dict(turn=round(v/km,2),variant=var,bal=r['bal'],
            reup_err=100*(r['reup_umol']/ref['reup_umol']-1),
            pool_err=100*(r['pool']/ref['pool']-1),
            bmg_err=r['bmg_pct']-ref['bmg_pct'],
            lum_err=100*(r['lumen_b']/ref['lumen_b']-1)))
    rows.append(dict(turn=round(v/km,2),variant='ref',bal=ref['bal'],
                     reup_err=0.0,pool_err=0.0,bmg_err=0.0,lum_err=0.0))
d=pd.DataFrame(rows); pd.set_option('display.width',220)
print(d.to_string(index=False,float_format=lambda x:f'{x:+8.3f}'))
print()
print('mean |error| vs converged reference:')
for var,g in d[d.variant!='ref'].groupby('variant'):
    print(f'  {var:5s} reuptake {g.reup_err.abs().mean():6.2f}%   pool {g.pool_err.abs().mean():6.2f}%   lumen {g.lum_err.abs().mean():6.2f}%')
