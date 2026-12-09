"""Three update rules for the pre-step cap.
  additive undamped : rf <- realised(rf)            (oscillates)
  additive damped   : rf <- rf + d*(realised - rf)
  multiplicative    : rf <- rf * realised(rf)       (should hit the target in one step)

Why multiplicative should win: demand(rf) = rf*D, and when serum is short
realised = supply/(rf*D). So rf*realised = supply/D exactly -- the scaling that
makes demand equal supply, reached in a single step with no overshoot.
"""
import numpy as np, pandas as pd, roadrunner
SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
IDS=['Conjugation_Step1_UGT1A1','BMG_Reuptake','BDG_Reuptake','MRP2_Bile_Secretion',
     'MRP2_Bile_BMG','MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}
VB0,VD0=_rr['Vmax_Reuptake_BMG'],_rr['Vmax_Reuptake_BDG']

def run(v,k,cb,supply,rule,damp=0.2,n=2200,settle=800):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    rr['Vmax_Reuptake_BMG']=VB0; rr['Vmax_Reuptake_BDG']=VD0
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(settle): rr.simulate(0,DT,2)
    p0=sum(rr[s] for s in POOL); b_in=b_reup=b_out=0.0
    rf=1.0; hist=[]; unmet_tot=0.0
    for _ in range(n):
        rr['Vmax_Reuptake_BMG']=VB0*rf; rr['Vmax_Reuptake_BDG']=VD0*rf
        R=rr.model.getReactionRates(); pre={r:R[IX[r]] for r in IX}
        rr.simulate(0,DT,2)
        R=rr.model.getReactionRates(); post={r:R[IX[r]] for r in IX}
        tr=lambda r:0.5*(pre[r]+post[r])
        b_in+=max(0.0,tr('Conjugation_Step1_UGT1A1'))*DT
        dem=max(0.0,tr('BMG_Reuptake')+tr('BDG_Reuptake'))*DT; b_reup+=dem
        b_out+=(max(0.0,tr('MRP2_Bile_Secretion')+tr('MRP2_Bile_BMG'))*DT
                +max(0.0,tr('MRP3_Sinusoidal_Efflux')+tr('MRP3_Sinusoidal_Efflux_BDG'))*DT)
        realised = 1.0 if dem<=supply else supply/dem
        unmet_tot += max(0.0, dem-supply)
        if rule=='undamped':   rf = realised
        elif rule=='damped':   rf = rf + damp*(realised-rf)
        elif rule=='mult':     rf = min(1.0, max(1e-9, rf*realised))
        hist.append(rf)
    p1=sum(rr[s] for s in POOL); tin=b_in+b_reup
    bal=100.0*(tin-b_out-(p1-p0))/max(tin,1e-30)
    h=np.array(hist[-300:])
    return dict(bal=bal,turn=v/k,rule=rule,osc=np.abs(np.diff(h)).mean(),
                rf=h.mean(),unmet_pct=100*unmet_tot/max(tin,1e-30))

rows=[]
for v in np.geomspace(3.79,91.76,5):
    for k in np.geomspace(1.01,24.39,4):
        for rule in ['undamped','damped','mult']:
            rows.append(run(v,k,0.37,4e-4,rule))
d=pd.DataFrame(rows); d.to_csv('update_rule.csv',index=False)
N={'undamped':'rf <- realised (undamped)','damped':'rf <- rf + 0.2*(realised-rf)','mult':'rf <- rf * realised'}
print('%-32s %13s %13s %12s %14s'%('update rule','ledger med','ledger max','osc/step','unmet reuptake'))
for r in ['undamped','damped','mult']:
    g=d[d['rule']==r]
    print('%-32s %+12.4f%% %+12.4f%% %12.2e %13.3f%%'%(
        N[r],g.bal.median(),g.bal.abs().max(),g.osc.max(),g.unmet_pct.mean()))
