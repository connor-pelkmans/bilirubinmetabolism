"""Stage 3: isolated hepatocyte WITH serum conjugate present, so the reuptake
reactions actually carry flux and CC3D's claw-back correction is exercised."""
import numpy as np, pandas as pd, roadrunner
from scipy.stats import spearmanr

SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
R_OUT=['MRP2_Bile_Secretion','MRP2_Bile_BMG','MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
IDS=['Conjugation_Step1_UGT1A1','BMG_Reuptake','BDG_Reuptake']+R_OUT
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}

def run(vmax_mrp3,km_mrp3,serum_cb,realized=0.555,n=2000,settle=1000):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=serum_cb*0.6; rr['Bilirubin_Plasma_BDG']=serum_cb*0.4
    rr['Vmax_MRP3']=vmax_mrp3; rr['Km_MRP3']=km_mrp3
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(settle): rr.simulate(0,DT,2)
    p0=sum(rr[s] for s in POOL)
    b_in=b_reup=b_out=b_ret=fail=0.0; nclamp=0
    for _ in range(n):
        R=rr.model.getReactionRates(); pre={r:R[IX[r]] for r in IX}
        rr.simulate(0,DT,2)
        R=rr.model.getReactionRates(); post={r:R[IX[r]] for r in IX}
        tr=lambda r:0.5*(pre[r]+post[r])
        b_in+=max(0.0,tr('Conjugation_Step1_UGT1A1'))*DT
        dem=max(0.0,tr('BMG_Reuptake')+tr('BDG_Reuptake'))*DT
        b_reup+=dem
        b_out+=(max(0.0,tr('MRP2_Bile_Secretion')+tr('MRP2_Bile_BMG'))*DT
                +max(0.0,tr('MRP3_Sinusoidal_Efflux')+tr('MRP3_Sinusoidal_Efflux_BDG'))*DT)
        unmet=dem*(1.0-realized)
        if unmet>0:
            for key,sh in (('BMG_Unbound',0.6),('BDG',0.4)):
                amt=unmet*sh; cur=rr[key]; new=cur-amt
                if new<0.0 and amt>0.0:
                    fail+=amt-cur; new=0.0; nclamp+=1
                rr[key]=new; b_ret+=cur-new
    p1=sum(rr[s] for s in POOL); dS=p1-p0; tin=b_in+b_reup
    bal=100.0*(tin-(b_out+b_ret)-dS)/max(tin,1e-30)
    return dict(bal=bal,turn=vmax_mrp3/km_mrp3,serum_cb=serum_cb,
                fail_pct=100.0*fail/max(tin,1e-30),clamp=nclamp/(2.0*n),pool=p1,
                reup_share=100*b_reup/max(tin,1e-30))

rows=[]
for v in np.geomspace(3.79,91.76,6):
    for k in np.geomspace(1.01,24.39,6):
        for cb in [0.1,0.37,1.0,2.0]:
            r=run(v,k,cb); r.update(Vmax_MRP3=v,Km_MRP3=k); rows.append(r)
d=pd.DataFrame(rows); d.to_csv('ledger_serum.csv',index=False)
print('balance %%: min %+.3f med %+.3f max %+.3f | all>0: %s'%(d.bal.min(),d.bal.median(),d.bal.max(),(d.bal>0).all()))
print('rho(bal,turnover)=%+.3f   rho(bal,serum_cb)=%+.3f'%(spearmanr(d.turn,d.bal)[0],spearmanr(d.serum_cb,d.bal)[0]))
print('rho(bal,return_failed)=%+.3f ; failures explain %.1f%% of total imbalance'%(
    spearmanr(d.fail_pct,d.bal)[0], 100*d.fail_pct.sum()/max(d.bal.sum(),1e-9)))
print('runs over 5%% limit: %d / %d'%((d.bal>5).sum(),len(d)))
print()
for cb,g in d.groupby('serum_cb'):
    g=g.copy(); g['q']=pd.qcut(g.turn,3,labels=['low','mid','high'])
    s=g.groupby('q',observed=True).bal.median()
    print('serum CB %.2f uM | clamp-rate %.2f | bal by turnover  low %.3f  mid %.3f  high %.3f'%(
        cb,g.clamp.mean(),s['low'],s['mid'],s['high']))
