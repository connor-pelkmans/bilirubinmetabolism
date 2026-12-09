"""Damp the lagged feedback: rf <- rf + damp*(realised - rf). damp=1 is the
undamped version that oscillates; smaller values should settle it."""
import numpy as np, pandas as pd
import importlib.util
spec=importlib.util.spec_from_file_location("fb","feedback.py")
# re-use run() without re-running feedback.py's __main__ sweep
src=open("feedback.py").read().split("rows=[]")[0]
ns={}; exec(src,ns); run=ns['run']
rows=[]
for damp in [1.0,0.5,0.3,0.2,0.1,0.05]:
    for v in np.geomspace(3.79,91.76,4):
        for k in np.geomspace(1.01,24.39,4):
            r=run(v,k,0.37,supply=4e-4,mode='prestep',damp=damp)
            r['damp']=damp; rows.append(r)
d=pd.DataFrame(rows); d.to_csv('damp.csv',index=False)
print('%-6s %12s %12s %12s %10s'%('damp','ledger med','ledger max','osc/step','rf SD'))
for dv,g in d.groupby('damp'):
    print('%-6.2f %+11.4f%% %+11.4f%% %12.2e %10.4f'%(
        dv,g.bal.median(),g.bal.abs().max(),g.osc.max(),g.rf_sd.max()))
best=d.groupby('damp').apply(lambda g:g.bal.abs().max(),include_groups=False)
print()
print('lowest worst-case error at damp = %.2f (%.4f%%)'%(best.idxmin(),best.min()))
