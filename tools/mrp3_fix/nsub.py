"""How few sub-steps are needed to beat the pre-scaled cap?
Ground truth = 40 sub-steps. Compare 1,2,3,5,10 sub-steps and the damped cap."""
import numpy as np, pandas as pd, roadrunner, time
SBML='/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT=5.0/60.0; POOL=['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
_rr=roadrunner.RoadRunner(SBML); RIDS=_rr.model.getReactionIds()
IB,ID=RIDS.index('BMG_Reuptake'),RIDS.index('BDG_Reuptake')
VB0,VD0=_rr['Vmax_Reuptake_BMG'],_rr['Vmax_Reuptake_BDG']
SUP=4e-4

def setup(v,k,cb):
    rr=_rr; rr.resetAll()
    rr['fu_Albumin']=1.0; rr['Bilirubin_Plasma']=6.8048*0.0011
    rr['Bilirubin_Plasma_BMG']=cb*0.6; rr['Bilirubin_Plasma_BDG']=cb*0.4
    rr['Vmax_MRP3']=v; rr['Km_MRP3']=k
    rr['Vmax_Reuptake_BMG']=VB0; rr['Vmax_Reuptake_BDG']=VD0
    rr.integrator.absolute_tolerance=1e-12; rr.integrator.relative_tolerance=1e-10
    for _ in range(600): rr.simulate(0,DT,2)
    return rr

def run(v,k,cb,mode,nsub=1,n=700):
    rr=setup(v,k,cb); b,dd=cb*0.6,cb*0.4; rf=1.0; pool=[]; t0=time.time()
    for _ in range(n):
        if mode=='sub':
            got=0.0
            for _ in range(nsub):
                fr=max(0.0,1.0-got/SUP)
                rr['Bilirubin_Plasma_BMG']=b*fr; rr['Bilirubin_Plasma_BDG']=dd*fr
                R=rr.model.getReactionRates(); rate=max(0.0,R[IB]+R[ID])
                rr.simulate(0,DT/nsub,2)
                got=min(SUP,got+rate*(DT/nsub))
        else:
            rr['Bilirubin_Plasma_BMG']=b; rr['Bilirubin_Plasma_BDG']=dd
            rr['Vmax_Reuptake_BMG']=VB0*rf; rr['Vmax_Reuptake_BDG']=VD0*rf
            R=rr.model.getReactionRates(); pre=max(0.0,R[IB]+R[ID])
            rr.simulate(0,DT,2)
            R=rr.model.getReactionRates(); post=max(0.0,R[IB]+R[ID])
            dem=0.5*(pre+post)*DT
            rf=rf+0.2*((1.0 if dem<=SUP else SUP/dem)-rf)
        pool.append(sum(rr[s] for s in POOL))
    return np.array(pool[-250:]).mean(), time.time()-t0

rows=[]
for v in np.geomspace(3.79,91.76,3):
    for k in np.geomspace(1.01,24.39,3):
        truth,_=run(v,k,0.37,'sub',nsub=40)
        p,t=run(v,k,0.37,'cap'); rows.append(dict(turn=v/k,variant='damped cap',err=100*(p-truth)/truth,sec=t))
        for ns in [1,2,3,5,10]:
            p,t=run(v,k,0.37,'sub',nsub=ns)
            rows.append(dict(turn=v/k,variant=f'{ns} sub-step'+('s' if ns>1 else ''),err=100*(p-truth)/truth,sec=t))
d=pd.DataFrame(rows); d.to_csv('nsub.csv',index=False)
base=d[d.variant=='damped cap'].sec.mean()
print('%-16s %14s %14s %12s'%('variant','pool err med','pool err max','rel. cost'))
for vn in ['damped cap','1 sub-step','2 sub-steps','3 sub-steps','5 sub-steps','10 sub-steps']:
    g=d[d.variant==vn]
    print('%-16s %+13.2f%% %+13.2f%% %11.1fx'%(vn,g.err.median(),g.err.abs().max(),g.sec.mean()/base))
