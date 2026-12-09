"""Is the leak IN MRP3, or in the reuptake path that MRP3 happens to drive?
Vary MRP3 turnover and reuptake capacity independently."""
import numpy as np, pandas as pd, roadrunner
from scipy.stats import spearmanr
SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
IDS=['Conjugation_Step1_UGT1A1','BMG_Reuptake','BDG_Reuptake','MRP2_Bile_Secretion',
     'MRP2_Bile_BMG','MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}
VB0,VD0=_rr['Vmax_Reuptake_BMG'],_rr['Vmax_Reuptake_BDG']

def run(v_mrp3,k_mrp3,reup_scale,cb,realized=0.555,n=1800,settle=900):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v_mrp3; rr['Km_MRP3']=k_mrp3
    rr['Vmax_Reuptake_BMG']=VB0*reup_scale; rr['Vmax_Reuptake_BDG']=VD0*reup_scale
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(settle): rr.simulate(0,DT,2)
    p0=sum(rr[s] for s in POOL); b_in=b_reup=b_out=b_ret=0.0
    for _ in range(n):
        R=rr.model.getReactionRates(); pre={r:R[IX[r]] for r in IX}
        rr.simulate(0,DT,2)
        R=rr.model.getReactionRates(); post={r:R[IX[r]] for r in IX}
        tr=lambda r:0.5*(pre[r]+post[r])
        b_in+=max(0.0,tr('Conjugation_Step1_UGT1A1'))*DT
        dem=max(0.0,tr('BMG_Reuptake')+tr('BDG_Reuptake'))*DT; b_reup+=dem
        b_out+=(max(0.0,tr('MRP2_Bile_Secretion')+tr('MRP2_Bile_BMG'))*DT
                +max(0.0,tr('MRP3_Sinusoidal_Efflux')+tr('MRP3_Sinusoidal_Efflux_BDG'))*DT)
        unmet=dem*(1.0-realized)
        for key,sh in (('BMG_Unbound',0.6),('BDG',0.4)):
            amt=unmet*sh; cur=rr[key]; new=max(0.0,cur-amt); rr[key]=new; b_ret+=cur-new
    p1=sum(rr[s] for s in POOL); tin=b_in+b_reup
    bal=100.0*(tin-(b_out+b_ret)-(p1-p0))/max(tin,1e-30)
    return dict(bal=bal,turn=v_mrp3/k_mrp3,reup=reup_scale,cb=cb,
                reup_share=100*b_reup/max(tin,1e-30))

rows=[]
for v in np.geomspace(3.79,91.76,5):
    for rs in [0.0,0.1,0.25,0.5,1.0,2.0]:
        rows.append(run(v,5.0,rs,0.37))
d=pd.DataFrame(rows); d.to_csv('attribute.csv',index=False)

print("A) REUPTAKE CAPACITY OFF vs ON, across the full MRP3 range")
print("%-10s %12s %12s"%("reup x","ledger median","ledger max"))
for rs,g in d.groupby('reup'):
    print("%-10.2f %+11.4f%% %+11.4f%%"%(rs,g.bal.median(),g.bal.abs().max()))
print()
z=d[d.reup==0.0]
print("  With reuptake switched OFF entirely, MRP3 spans %.1f-%.1f turnover:"%(d.turn.min(),d.turn.max()))
print("  ledger error %.2e%% to %.2e%%  -> MRP3 alone conserves mass"%(z.bal.abs().min(),z.bal.abs().max()))
print()
print("B) CORRELATIONS (reuptake active)")
a=d[d.reup>0]
print("  rho(error, MRP3 turnover)      = %+.3f"%spearmanr(a.turn,a.bal)[0])
print("  rho(error, reuptake capacity)  = %+.3f"%spearmanr(a.reup,a.bal)[0])
print("  rho(error, reuptake share of inflow) = %+.3f"%spearmanr(a.reup_share,a.bal)[0])
