"""Coupled hepatocyte + sinusoid-lumen harness.

Reproduces the CC3D coupling for the conjugate ledger, then tests fixes.
k identical hepatocytes share one lumen cell (they are identical, so one
roadrunner instance is stepped and its demand multiplied by k).

Variants
  base : current shipped code  (demand from c0, quadrature settlement, claw-back)
  damp : the damped Vmax cap I shipped (lagged realised fraction)
  fix  : supply-consistent demand pre-step + settlement takes it in full
  ref  : n_sub sub-steps per coupling step (ground truth; splitting error -> 0)
"""
import math, numpy as np, pandas as pd, roadrunner

SBML = '/mnt/user-data/uploads/Simulation/Bilirubin_Metabolism_V2.xml'
DT        = 5.0/60.0          # coupling step, min  (dt_coupling_s = 5.0)
HEP_VOL_L = 1.4/1.5e11        # 9.3333e-12 L
FU_CB     = 0.007
PV        = 1.0               # SBML Plasma compartment
FU_ALB    = 0.0011
UCB_IN    = 6.8048
A_WASH    = 60.0/7.18         # 1/residence, min^-1  (dt*A_WASH = 0.696)

POOL   = ['BMG_Unbound','BMG_Bound','BDG','BDG_Bound']
R_REUP = ['BMG_Reuptake','BDG_Reuptake']
R_MRP3 = ['MRP3_Sinusoidal_Efflux','MRP3_Sinusoidal_Efflux_BDG']
R_MRP2 = ['MRP2_Bile_Secretion','MRP2_Bile_BMG']
R_C1   = ['Conjugation_Step1_UGT1A1']
IDS    = R_REUP+R_MRP3+R_MRP2+R_C1
_rr    = roadrunner.RoadRunner(SBML)
RIDS   = _rr.model.getReactionIds()
IX     = {r:RIDS.index(r) for r in IDS}


def quad(dm, content, dep, v, dt, a_wash, cav):
    """The settlement quadrature, exactly as in BilirubinLobuleSteppables."""
    if dm <= 0.0 or v <= 0.0:
        return 0.0
    kk = dm/(dt*cav*v) if (cav > 1e-30 and dt > 0) else 0.0
    c0 = max(0.0, (content-dep)/v)
    ss = dep/(v*dt) if dt > 0 else 0.0
    lam = kk + a_wash
    if lam*dt < 1e-12:
        integ = c0*dt + 0.5*ss*dt*dt
    else:
        cinf  = ss/lam
        integ = cinf*dt + (c0-cinf)*(1.0-math.exp(-lam*dt))/lam
    return min(max(0.0, kk*integ*v), max(0.0, content))


def run(variant, k=1.72, v=3.0e-12, n=4000, settle=800, n_sub=1,
        vmax_mrp3=None, km_mrp3=None, damp=0.2, seed_b=0.7957, seed_d=0.5456):
    rr = _rr; rr.resetAll()
    rr['fu_Albumin'] = FU_ALB
    rr['Bilirubin_Plasma'] = UCB_IN*FU_ALB*PV
    if vmax_mrp3 is not None: rr['Vmax_MRP3'] = vmax_mrp3
    if km_mrp3   is not None: rr['Km_MRP3']   = km_mrp3
    rr.integrator.absolute_tolerance = 1e-12
    rr.integrator.relative_tolerance = 1e-10
    vb0 = rr['Vmax_Reuptake_BMG']; vd0 = rr['Vmax_Reuptake_BDG']

    cb, cd = seed_b, seed_d          # lumen conc, uM
    rf = 1.0                         # damp variant state
    dep_prev_b = dep_prev_d = 0.0    # lagged MRP3 source for 'fix'

    def rates():
        R = rr.model.getReactionRates()
        return {r: R[IX[r]] for r in IDS}

    # ---- settle: lumen held at seed, no ledger ----
    for _ in range(settle):
        rr['Bilirubin_Plasma_BMG'] = cb*FU_CB*PV
        rr['Bilirubin_Plasma_BDG'] = cd*FU_CB*PV
        rr.simulate(0, DT, 2)

    CONV = HEP_VOL_L*k          # uM (unity compartment) -> umol
    p0 = sum(rr[s] for s in POOL)*CONV
    acc = dict(c1=0.0, reup=0.0, out=0.0, ret=0.0, fail=0.0,
               dem=0.0, realised=0.0, nclamp=0, wash=0.0, dep=0.0)

    for _ in range(n):
        rr['Bilirubin_Plasma_BMG'] = cb*FU_CB*PV
        rr['Bilirubin_Plasma_BDG'] = cd*FU_CB*PV
        pre = rates()

        # ---------- pre-step Vmax handling ----------
        if variant == 'damp':
            rr['Vmax_Reuptake_BMG'] = vb0*rf
            rr['Vmax_Reuptake_BDG'] = vd0*rf
        elif variant == 'fix':
            # predict this step's deliverable, from the UNSCALED demand
            rr['Vmax_Reuptake_BMG'] = vb0
            rr['Vmax_Reuptake_BDG'] = vd0
            dm_b0 = max(0.0, pre['BMG_Reuptake'])*HEP_VOL_L*DT*k
            dm_d0 = max(0.0, pre['BDG_Reuptake'])*HEP_VOL_L*DT*k
            tk_b = quad(dm_b0, cb*v+dep_prev_b, dep_prev_b, v, DT, A_WASH, cb)
            tk_d = quad(dm_d0, cd*v+dep_prev_d, dep_prev_d, v, DT, A_WASH, cd)
            rb = (tk_b/dm_b0) if dm_b0 > 1e-300 else 1.0
            rd = (tk_d/dm_d0) if dm_d0 > 1e-300 else 1.0
            rr['Vmax_Reuptake_BMG'] = vb0*min(1.0, max(0.0, rb))
            rr['Vmax_Reuptake_BDG'] = vd0*min(1.0, max(0.0, rd))
        else:
            rr['Vmax_Reuptake_BMG'] = vb0
            rr['Vmax_Reuptake_BDG'] = vd0

        # ---------- step (sub-stepped for the reference) ----------
        if variant == 'ref':
            dsub = DT/n_sub
            dm_b = dm_d = 0.0; dep_b = dep_d = 0.0; c1 = 0.0; out = 0.0
            for _s in range(n_sub):
                rr['Bilirubin_Plasma_BMG'] = cb*FU_CB*PV
                rr['Bilirubin_Plasma_BDG'] = cd*FU_CB*PV
                a = rates(); rr.simulate(0, dsub, 2); b = rates()
                tr = lambda r: 0.5*(a[r]+b[r])
                qb = max(0.0, tr('BMG_Reuptake'))*HEP_VOL_L*dsub*k
                qd = max(0.0, tr('BDG_Reuptake'))*HEP_VOL_L*dsub*k
                eb = max(0.0, tr(R_MRP3[0]))*HEP_VOL_L*dsub*k
                ed = max(0.0, tr(R_MRP3[1]))*HEP_VOL_L*dsub*k
                c1  += max(0.0, tr(R_C1[0]))*HEP_VOL_L*dsub*k
                out += (max(0.0, tr(R_MRP2[0]))+max(0.0, tr(R_MRP2[1])))*HEP_VOL_L*dsub*k
                out += eb+ed
                # lumen updated inside the sub-step: supply is honoured exactly
                cb = (cb*v + eb); cd = (cd*v + ed)
                tb = min(qb, max(0.0, cb)); td = min(qd, max(0.0, cd))
                cb = max(0.0, cb-tb)/v; cd = max(0.0, cd-td)/v
                cb *= math.exp(-A_WASH*dsub); cd *= math.exp(-A_WASH*dsub)
                cb += seed_b*(1.0-math.exp(-A_WASH*dsub))
                cd += seed_d*(1.0-math.exp(-A_WASH*dsub))
                dm_b += qb; dm_d += qd; dep_b += eb; dep_d += ed
                acc['realised'] += tb+td
                # the SBML took qb but only tb was available -> return the gap
                for key, amt in (('BMG_Unbound', qb-tb), ('BDG', qd-td)):
                    if amt == 0.0: continue
                    cur = rr[key]*CONV; new = cur-amt
                    if new < 0.0 and amt > 0.0:
                        acc['fail'] += amt-cur; new = 0.0; acc['nclamp'] += 1
                    rr[key] = new/CONV; acc['ret'] += cur-new
            acc['c1'] += c1; acc['out'] += out
            acc['dem'] += dm_b+dm_d; acc['reup'] += dm_b+dm_d
            acc['dep'] += dep_b+dep_d
            continue

        a = pre; rr.simulate(0, DT, 2); b = rates()
        tr = lambda r: 0.5*(a[r]+b[r])

        dm_b = max(0.0, tr('BMG_Reuptake'))*HEP_VOL_L*DT*k
        dm_d = max(0.0, tr('BDG_Reuptake'))*HEP_VOL_L*DT*k
        dep_b = max(0.0, tr(R_MRP3[0]))*HEP_VOL_L*DT*k
        dep_d = max(0.0, tr(R_MRP3[1]))*HEP_VOL_L*DT*k
        acc['c1']  += max(0.0, tr(R_C1[0]))*HEP_VOL_L*DT*k
        acc['out'] += (max(0.0, tr(R_MRP2[0]))+max(0.0, tr(R_MRP2[1])))*HEP_VOL_L*DT*k
        acc['out'] += dep_b+dep_d
        acc['dem'] += dm_b+dm_d; acc['reup'] += dm_b+dm_d
        acc['dep'] += dep_b+dep_d

        # ---------- MRP3 deposition into the lumen ----------
        cb += dep_b/v; cd += dep_d/v

        # ---------- settlement ----------
        if variant == 'fix':
            # demand is already supply-consistent: honour it in full
            tk_b = min(dm_b, max(0.0, cb*v))
            tk_d = min(dm_d, max(0.0, cd*v))
        else:
            tk_b = quad(dm_b, cb*v, dep_b, v, DT, A_WASH, cb)
            tk_d = quad(dm_d, cd*v, dep_d, v, DT, A_WASH, cd)
        cb = max(0.0, cb*v-tk_b)/v; cd = max(0.0, cd*v-tk_d)/v
        acc['realised'] += tk_b+tk_d

        # ---------- washout + portal inflow ----------
        f = math.exp(-A_WASH*DT)
        acc['wash'] += (cb+cd)*v*(1.0-f)
        cb = cb*f + seed_b*(1.0-f); cd = cd*f + seed_d*(1.0-f)

        # ---------- claw-back of the shortfall ----------
        sf_b = dm_b-tk_b; sf_d = dm_d-tk_d
        for key, amt in (('BMG_Unbound', sf_b), ('BDG', sf_d)):
            if amt == 0.0: continue
            cur = rr[key]*CONV; new = cur-amt
            if new < 0.0 and amt > 0.0:
                acc['fail'] += amt-cur; new = 0.0; acc['nclamp'] += 1
            rr[key] = new/CONV; acc['ret'] += cur-new

        # ---------- damp variant: update the lagged fraction ----------
        if variant == 'damp':
            dtot = dm_b+dm_d
            realised = ((tk_b+tk_d)/dtot) if dtot > 0 else 1.0
            rf = rf + damp*(min(1.0, max(0.0, realised))-rf)

    p1 = sum(rr[s] for s in POOL)*CONV
    tin = acc['c1']+acc['reup']
    bal = 100.0*(tin-(acc['out']+acc['ret'])-(p1-p0))/max(tin, 1e-30)
    return dict(variant=variant, bal=bal,
                fail_pct=100.0*acc['fail']/max(tin, 1e-30),
                realised_frac=acc['realised']/max(acc['dem'], 1e-30),
                reup_umol=acc['realised'], dem_umol=acc['dem'],
                pool=p1, bmg_pct=100.0*rr['BMG_Unbound']*CONV/max(p1, 1e-30),
                lumen_b=cb, lumen_d=cd, nclamp=acc['nclamp'],
                vmax_mrp3=rr['Vmax_MRP3'], km_mrp3=rr['Km_MRP3'])
