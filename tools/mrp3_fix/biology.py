"""Which rule best represents the biology?

REFERENCE (physically faithful): serum conjugate is a finite, DEPLETABLE pool.
Sub-step the 5 s coupling interval; at each sub-step the hepatocyte takes
reuptake at the Michaelis-Menten rate for the CURRENT serum concentration, and
that mass leaves serum. Uptake self-limits as substrate runs out, exactly as in
a real sinusoid.

APPROXIMATIONS: hold serum fixed across the step and pre-scale the reuptake Vmax
by a factor derived from the previous step (damped or multiplicative).
"""
import numpy as np, pandas as pd, roadrunner
SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0
POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
IDS=['BMG_Reuptake','BDG_Reuptake']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IX={r:RIDS.index(r) for r in IDS}
VB0,VD0=_rr['Vmax_Reuptake_BMG'],_rr['Vmax_Reuptake_BDG']
SERUM_PER_STEP=4e-4           # conjugate delivered to this cell's serum each step

def setup(v,k,cb):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    rr['Vmax_Reuptake_BMG']=VB0; rr['Vmax_Reuptake_BDG']=VD0
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(700): rr.simulate(0,DT,2)
    return rr

def run(v,k,cb,mode,nsub=25,n=900):
    rr=setup(v,k,cb)
    cb0_b, cb0_d = cb*0.6, cb*0.4
    rf=1.0; taken=[]; pool=[]
    for _ in range(n):
        if mode=='reference':
            # serum is finite and depletes as the cell takes from it
            sb, sd = cb0_b, cb0_d
            budget = SERUM_PER_STEP
            got=0.0
            for _ in range(nsub):
                rr['Bilirubin_Plasma_BMG']=sb; rr['Bilirubin_Plasma_BDG']=sd
                R=rr.model.getReactionRates()
                rate=max(0.0,R[IX['BMG_Reuptake']]+R[IX['BDG_Reuptake']])
                rr.simulate(0,DT/nsub,2)
                amt=rate*(DT/nsub)
                amt=min(amt,max(0.0,budget-got)); got+=amt
                frac=1.0-(got/SERUM_PER_STEP if SERUM_PER_STEP>0 else 0)
                sb=cb0_b*max(0.0,frac); sd=cb0_d*max(0.0,frac)
            taken.append(got)
        else:
            rr['Bilirubin_Plasma_BMG']=cb0_b; rr['Bilirubin_Plasma_BDG']=cb0_d
            rr['Vmax_Reuptake_BMG']=VB0*rf; rr['Vmax_Reuptake_BDG']=VD0*rf
            R=rr.model.getReactionRates()
            pre=max(0.0,R[IX['BMG_Reuptake']]+R[IX['BDG_Reuptake']])
            rr.simulate(0,DT,2)
            R=rr.model.getReactionRates()
            post=max(0.0,R[IX['BMG_Reuptake']]+R[IX['BDG_Reuptake']])
            dem=0.5*(pre+post)*DT
            got=min(dem,SERUM_PER_STEP); taken.append(got)
            realised=1.0 if dem<=SERUM_PER_STEP else SERUM_PER_STEP/dem
            rf = rf+0.2*(realised-rf) if mode=='damped' else min(1.0,max(1e-9,rf*realised))
        pool.append(sum(rr[s] for s in POOL))
    return np.array(taken[-300:]), np.array(pool[-300:])

rows=[]
for v in np.geomspace(3.79,91.76,4):
    for k in np.geomspace(1.01,24.39,3):
        ref_t,ref_p=run(v,k,0.37,'reference')
        for mode in ['damped','mult']:
            t,p=run(v,k,0.37,mode)
            rows.append(dict(turn=v/k,mode=mode,
                uptake_err=100*(t.mean()-ref_t.mean())/max(ref_t.mean(),1e-30),
                pool_err=100*(p.mean()-ref_p.mean())/max(ref_p.mean(),1e-30)))
d=pd.DataFrame(rows); d.to_csv('biology.csv',index=False)
print('Deviation from the physically faithful reference (serum depletes within the step):')
print('%-24s %22s %22s'%('rule','reuptake flux error','hepatocyte pool error'))
for m,lab in [('damped','rf <- rf + 0.2*(meas-rf)'),('mult','rf <- rf * measured')]:
    g=d[d['mode']==m]
    print('%-24s   med %+7.2f%%  max %+7.2f%%   med %+7.2f%%  max %+7.2f%%'%(
        lab,g.uptake_err.median(),g.uptake_err.abs().max(),
        g.pool_err.median(),g.pool_err.abs().max()))
