"""Stage 4: test candidate fixes for the claw-back leak."""
import numpy as np, pandas as pd, roadrunner
from scipy.stats import spearmanr

SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
IDS=['Conjugation_Step1_UGT1A1','BMG_Reuptake','BDG_Reuptake','MRP2_Bile_Secretion',
     'MRP2_Bile_BMG','MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}
GRP={'BMG_Unbound':['BMG_Unbound','BMG_Bound'],'BDG':['BDG','BDG_Bound']}

def run(v,k,cb,mode,realized=0.555,n=2000,settle=1000):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(settle): rr.simulate(0,DT,2)
    p0=sum(rr[s] for s in POOL)
    b_in=b_reup=b_out=b_ret=fail=0.0; debt={'BMG_Unbound':0.0,'BDG':0.0}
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
            amt=unmet*sh + debt[key]; debt[key]=0.0
            if amt<=0: continue
            if mode in ('current','ledger'):
                cur=rr[key]; new=cur-amt
                if new<0.0: fail+=amt-cur; new=0.0
                rr[key]=new; b_ret+=cur-new
            elif mode=='spread':          # take from unbound AND ligandin-bound
                sp=GRP[key]; tot=sum(rr[s] for s in sp)
                take=min(amt,tot)
                if tot>0:
                    for s in sp: rr[s]=rr[s]-take*(rr[s]/tot)
                fail+=amt-take; b_ret+=take
            elif mode=='debt':            # spread, and carry any remainder forward
                sp=GRP[key]; tot=sum(rr[s] for s in sp)
                take=min(amt,tot)
                if tot>0:
                    for s in sp: rr[s]=rr[s]-take*(rr[s]/tot)
                debt[key]=amt-take; b_ret+=take
    p1=sum(rr[s] for s in POOL); dS=p1-p0; tin=b_in+b_reup
    out=b_out+b_ret+(fail if mode=='ledger' else 0.0)
    carried=sum(debt.values())
    bal=100.0*(tin-out-dS-(carried if mode=='debt' else 0.0))/max(tin,1e-30)
    return dict(bal=bal,turn=v/k,serum_cb=cb,mode=mode)

rows=[]
for v in np.geomspace(3.79,91.76,6):
    for k in np.geomspace(1.01,24.39,6):
        for cb in [0.37,1.0]:
            for mode in ['current','ledger','spread','debt']:
                rows.append(run(v,k,cb,mode))
d=pd.DataFrame(rows); d.to_csv('fix_comparison.csv',index=False)
NAME={'current':'as shipped','ledger':'A: book return_failed in ledger',
      'spread':'B: claw back from bound pools too','debt':'C: B + carry remainder forward'}
print('%-36s %9s %9s %9s %7s'%('variant','median %','p95 %','max %','n>5%'))
for m in ['current','ledger','spread','debt']:
    g=d[d['mode']==m]
    print('%-36s %+9.4f %+9.4f %+9.4f %7d'%(NAME[m],g.bal.median(),g.bal.quantile(.95),g.bal.max(),(g.bal.abs()>5).sum()))
print()
for m in ['current','ledger','spread','debt']:
    g=d[d['mode']==m]
    print('  %-34s rho(bal, MRP3 turnover) = %+.3f'%(NAME[m],spearmanr(g.turn,g.bal)[0]))
