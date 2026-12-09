"""Does the pre-step cap oscillate? Make the realised fraction EMERGENT:
serum can supply only a fixed amount per step, so capping Vmax lowers demand,
which raises the realised fraction, which raises Vmax again -- a lagged loop."""
import numpy as np, pandas as pd, roadrunner
SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
IDS=['Conjugation_Step1_UGT1A1','BMG_Reuptake','BDG_Reuptake','MRP2_Bile_Secretion',
     'MRP2_Bile_BMG','MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}
VB0,VD0=_rr['Vmax_Reuptake_BMG'],_rr['Vmax_Reuptake_BDG']

def run(v,k,cb,supply,mode,n=2500,settle=800,damp=1.0):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    rr['Vmax_Reuptake_BMG']=VB0; rr['Vmax_Reuptake_BDG']=VD0
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(settle): rr.simulate(0,DT,2)
    p0=sum(rr[s] for s in POOL); b_in=b_reup=b_out=b_ret=0.0
    rf=1.0; hist=[]
    for i in range(n):
        if mode=='prestep':
            rr['Vmax_Reuptake_BMG']=VB0*rf; rr['Vmax_Reuptake_BDG']=VD0*rf
        R=rr.model.getReactionRates(); pre={r:R[IX[r]] for r in IX}
        rr.simulate(0,DT,2)
        R=rr.model.getReactionRates(); post={r:R[IX[r]] for r in IX}
        tr=lambda r:0.5*(pre[r]+post[r])
        b_in+=max(0.0,tr('Conjugation_Step1_UGT1A1'))*DT
        dem=max(0.0,tr('BMG_Reuptake')+tr('BDG_Reuptake'))*DT
        b_reup+=dem
        b_out+=(max(0.0,tr('MRP2_Bile_Secretion')+tr('MRP2_Bile_BMG'))*DT
                +max(0.0,tr('MRP3_Sinusoidal_Efflux')+tr('MRP3_Sinusoidal_Efflux_BDG'))*DT)
        realized = 1.0 if dem<=supply else supply/dem          # emergent
        if mode=='current':
            unmet=dem*(1.0-realized)
            for key,sh in (('BMG_Unbound',0.6),('BDG',0.4)):
                amt=unmet*sh; cur=rr[key]; new=max(0.0,cur-amt); rr[key]=new; b_ret+=cur-new
        else:
            rf_new=min(1.0,max(1e-6,realized))
            rf = rf + damp*(rf_new-rf)
        hist.append(rf if mode=='prestep' else realized)
    p1=sum(rr[s] for s in POOL); tin=b_in+b_reup
    bal=100.0*(tin-(b_out+b_ret)-(p1-p0))/max(tin,1e-30)
    h=np.array(hist[-400:])
    return dict(bal=bal,turn=v/k,rf_mean=h.mean(),rf_sd=h.std(),
                rf_min=h.min(),rf_max=h.max(),
                osc=np.abs(np.diff(h)).mean())

rows=[]
for v in np.geomspace(3.79,91.76,5):
    for k in np.geomspace(1.01,24.39,5):
        for cb in [0.37,1.0]:
            for mode in ['current','prestep']:
                r=run(v,k,cb,supply=4e-4,mode=mode); r.update(mode=mode,cb=cb); rows.append(r)
d=pd.DataFrame(rows); d.to_csv('feedback.csv',index=False)
for m,lab in [('current','as shipped (claw back after)'),('prestep','D: cap before the step')]:
    g=d[d['mode']==m]
    print('%-32s ledger: med %+.4f%%  max|%.4f|%%   over 5%%: %d/%d'%(
        lab,g.bal.median(),g.bal.abs().max(),(g.bal.abs()>5).sum(),len(g)))
g=d[d['mode']=='prestep']
print()
print('feedback loop, last 400 steps:')
print('  realised fraction  mean %.3f   within-run SD %.5f   range %.3f-%.3f'%(
    g.rf_mean.mean(),g.rf_sd.max(),g.rf_min.min(),g.rf_max.max()))
print('  mean step-to-step change: %.2e  (oscillation would show here)'%g.osc.max())
print('  worst-case within-run SD across all %d conditions: %.2e'%(len(g),g.rf_sd.max()))
