"""Stage 5: the pre-step fix. Instead of letting the SBML credit reuptake that
serum cannot supply and clawing it back afterwards, scale the reuptake Vmax by
the realised fraction BEFORE stepping, so the mass is never created."""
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

def run(v,k,cb,mode,realized=0.555,n=2000,settle=1000):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    if mode=='prestep':                      # serum limit applied up front
        rr['Vmax_Reuptake_BMG']=VB0*realized; rr['Vmax_Reuptake_BDG']=VD0*realized
    else:
        rr['Vmax_Reuptake_BMG']=VB0; rr['Vmax_Reuptake_BDG']=VD0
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
        if mode=='current':
            unmet=dem*(1.0-realized)
            for key,sh in (('BMG_Unbound',0.6),('BDG',0.4)):
                amt=unmet*sh; cur=rr[key]; new=max(0.0,cur-amt)
                rr[key]=new; b_ret+=cur-new
    p1=sum(rr[s] for s in POOL); tin=b_in+b_reup
    bal=100.0*(tin-(b_out+b_ret)-(p1-p0))/max(tin,1e-30)
    return dict(bal=bal,turn=v/k,serum_cb=cb,mode=mode)

rows=[]
for v in np.geomspace(3.79,91.76,6):
    for k in np.geomspace(1.01,24.39,6):
        for cb in [0.37,1.0]:
            for mode in ['current','prestep']:
                rows.append(run(v,k,cb,mode))
d=pd.DataFrame(rows); d.to_csv('fix_prestep.csv',index=False)
N={'current':'as shipped (claw back after)','prestep':'D: cap reuptake before the step'}
print('%-34s %8s %8s %8s %8s %7s'%('variant','min','median','p95','max','|>5%|'))
for m in ['current','prestep']:
    g=d[d['mode']==m].bal
    print('%-34s %+8.4f %+8.4f %+8.4f %+8.4f %7d'%(N[m],g.min(),g.median(),g.quantile(.95),g.max(),(g.abs()>5).sum()))
print()
for m in ['current','prestep']:
    g=d[d['mode']==m]
    print('  %-32s rho(bal, turnover) = %+.3f   mean|err| = %.4f %%'%(
        N[m],spearmanr(g.turn,g.bal)[0],g.bal.abs().mean()))
