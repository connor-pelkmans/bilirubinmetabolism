"""Reproduce the CC3D hepatocyte conjugate-ledger error in isolation.

Mimics the coupling loop in BilirubinLobuleSteppables.py: read pre-step reaction
rates, advance the SBML model by one coupling interval, read post-step rates,
book the flux as 0.5*(pre+post)*dt with a max(0, .) clamp, exactly as CC3D does.
Then compare the booked fluxes against the SBML model's own pool change.
"""
import numpy as np, roadrunner, pandas as pd

SBML = '/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT   = 5.0 / 60.0          # FreqSBML = 5 MCS, 1 MCS = 1 s  -> minutes
POOL = ['BMG_Unbound', 'BMG_Bound', 'BDG', 'BDG_Bound']
R_IN   = ['Conjugation_Step1_UGT1A1']
R_REUP = ['BMG_Reuptake', 'BDG_Reuptake']
R_OUT  = ['MRP2_Bile_Secretion', 'MRP2_Bile_BMG',
          'MRP3_Sinusoidal_Efflux', 'MRP3_Sinusoidal_Efflux_BDG']
PLASMA_UCB = 6.8048 * 0.0011     # free UCB seen by the hepatocyte (uM)

_rr = roadrunner.RoadRunner(SBML)
_rr.conservedMoietyAnalysis = False
RIDS = _rr.model.getReactionIds()
IX = {r: RIDS.index(r) for r in R_IN + R_REUP + R_OUT}


def run(vmax_mrp3, km_mrp3, dt=DT, n_steps=4000, settle=2000, extra=None):
    rr = _rr
    rr.resetAll()
    rr['fu_Albumin'] = 1.0
    rr['Bilirubin_Plasma'] = PLASMA_UCB
    rr['Vmax_MRP3'] = vmax_mrp3
    rr['Km_MRP3'] = km_mrp3
    if extra:
        for k, v in extra.items():
            rr[k] = v
    rr.integrator.absolute_tolerance = 1e-12
    rr.integrator.relative_tolerance = 1e-10

    # settle to steady state with the same stepping, no bookkeeping
    for _ in range(settle):
        rr.simulate(0, dt, 2)

    pool0 = sum(rr[s] for s in POOL)
    booked_in = booked_reup = booked_out = 0.0
    for _ in range(n_steps):
        R = rr.model.getReactionRates()
        pre = {r: R[IX[r]] for r in IX}
        rr.simulate(0, dt, 2)
        R = rr.model.getReactionRates()
        post = {r: R[IX[r]] for r in IX}
        trap = lambda r: 0.5 * (pre[r] + post[r])
        # CC3D books each group with a max(0, .) clamp, as in the steppable
        booked_in   += max(0.0, trap(R_IN[0])) * dt
        booked_reup += max(0.0, sum(trap(r) for r in R_REUP)) * dt
        booked_out  += (max(0.0, (trap('MRP2_Bile_Secretion')
                                  + trap('MRP2_Bile_BMG'))) * dt
                        + max(0.0, (trap('MRP3_Sinusoidal_Efflux')
                                    + trap('MRP3_Sinusoidal_Efflux_BDG'))) * dt)
    pool1 = sum(rr[s] for s in POOL)
    dS = pool1 - pool0
    tin = booked_in + booked_reup
    bal = 100.0 * (tin - booked_out - dS) / max(tin, 1e-30)
    return dict(bal=bal, pool=pool1, turn=vmax_mrp3 / km_mrp3,
                booked_in=tin, booked_out=booked_out, dS=dS)


if __name__ == '__main__':
    # the sweep's own sampled range for the two MRP3 parameters
    vm = np.geomspace(3.79, 91.76, 9)
    km = np.geomspace(1.01, 24.39, 9)
    rows = []
    for v in vm:
        for k in km:
            r = run(v, k)
            r.update(Vmax_MRP3=v, Km_MRP3=k)
            rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv('ledger_grid.csv', index=False)
    from scipy.stats import spearmanr
    print('n =', len(d))
    print('balance %%: min %+.3f  median %+.3f  max %+.3f' % (d.bal.min(), d.bal.median(), d.bal.max()))
    print('all same sign? ', (d.bal > 0).all() or (d.bal < 0).all())
    print('rho(bal, Vmax/Km) = %+.3f' % spearmanr(d.turn, d.bal)[0])
    print('rho(bal, Vmax)    = %+.3f' % spearmanr(d.Vmax_MRP3, d.bal)[0])
    print('rho(bal, Km)      = %+.3f' % spearmanr(d.Km_MRP3, d.bal)[0])
    print()
    d['q'] = pd.qcut(d.turn, 5, labels=False)
    print(d.groupby('q').agg(turn_med=('turn', 'median'), bal_med=('bal', 'median'),
                             bal_max=('bal', 'max')).round(3))
