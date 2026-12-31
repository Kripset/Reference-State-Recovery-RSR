"""Run each route alone and pooled for CA-125 (annual, 7 screens). Writes CSVs next to this file."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, 'out'); os.makedirs(OUT, exist_ok=True)
import sim_ca125 as S
import routes_ca125 as R
from efficient_info import eff

TIMES = np.arange(7.0); S.TIMES = TIMES; K = len(TIMES)
DELTA, SHIFT_AT = 0.20, 3          # assay recalibration: +0.20 log from screen index 3 on
VARIANTS = ["R2 (=ST)", "R3 alone", "R1 alone", "R1+R3 pooled (data)", "R1+R2+R3 pooled (prior)", "ROCA-lite"]


def z_scores(y, calib=None):
    """z for today's value against each route's baseline; unidentified routes fall back to R2."""
    out = {v: np.full(y.shape, np.nan) for v in VARIANTS[:-1]}
    ident = {v: np.zeros(y.shape, bool) for v in VARIANTS[:-1]}
    yy = y if calib is None else y - calib[None, :]
    for k in range(K):
        est = R.route_estimates(y, k, TIMES, calib)
        zf = (yy[:, k] - S.M) / np.sqrt(S.SB**2 + S.SX**2)
        for v, key in zip(VARIANTS[:-1], ["R2", "R3", "R1", "R1+R3", "R1+R2+R3"]):
            m, var, ok = est[key]
            z = (yy[:, k] - m) / np.sqrt(S.SX**2 + var)
            if key == "R2":
                out[v][:, k] = zf
            else:
                out[v][:, k] = np.where(ok, z, zf)
            ident[v][:, k] = ok
    return out, ident


def evaluate(yh, c, thr, label, calib=None, roca=True):
    zh, _ = z_scores(yh, calib); zc, idc = z_scores(c['y'], calib)
    if roca:
        yh2 = yh if calib is None else yh - calib[None, :]
        yc2 = c['y'] if calib is None else c['y'] - calib[None, :]
        zh["ROCA-lite"] = S.roca_bf(yh2, chunk=3000); zc["ROCA-lite"] = S.roca_bf(yc2, chunk=3000)
    rows = []
    elig = ~np.isnan(c['y'][:, 0])
    for v in zh:
        t = thr[v]
        fp = zh[v] > t[None, :]
        hit = (zc[v] > t[None, :]) & ~np.isnan(c['y'])
        det = hit.any(1); idx = hit.argmax(1)
        lead = np.where(det, c['dx'] - TIMES[idx], np.nan)
        r = dict(scenario=label, variant=v, sensitivity=det[elig].mean(), mean_lead_years=np.nanmean(lead[elig]),
                 fpr_per_screen=np.nanmean(fp), fpr_screen_after_shift=np.nanmean(fp[:, SHIFT_AT]),
                 healthy_any_false_alarm_7y=fp.any(1).mean())
        for s, m in [("no pre-change screen", elig & (c['npre'] == 0)), ("1 pre-change screen", elig & (c['npre'] == 1)),
                     ("2+ pre-change screens", elig & (c['npre'] >= 2))]:
            r["sens_" + s] = det[m].mean()
        rows.append(r)
    return rows, zh, zc


def main():
    rng = np.random.default_rng(20261228)
    NH, NC = 100000, 20000
    sims = {g: S.simulate(rng, NH, NC, S.SHIFTS[g]) for g in ["reference", "African (Pauler 2001)"]}
    # thresholds: 1% false alarms per screen in reference healthy, no assay shift
    yh_ref = sims["reference"][0]
    zh_ref, _ = z_scores(yh_ref); zh_ref["ROCA-lite"] = S.roca_bf(yh_ref, chunk=3000)
    thr = {v: np.nanquantile(zh_ref[v], 0.99, axis=0) for v in zh_ref}
    rows = []
    for g, (yh, c) in sims.items():
        rr, zh, zc = evaluate(yh, c, thr, g)
        rows += rr
    # assay-shift scenario on the reference population
    yh, c = sims["reference"]
    shift = np.where(np.arange(K) >= SHIFT_AT, DELTA, 0.0)
    yh_s = yh + shift[None, :]; c_s = dict(c); c_s['y'] = c['y'] + shift[None, :]
    rr, _, _ = evaluate(yh_s, c_s, thr, "reference + assay shift, uncorrected")
    rows += rr
    # Thm 8.6(a): the cohort (all healthy women screened that year) calibrates the shared offset
    d = np.median(np.diff(yh_s, axis=1), axis=0)            # year-on-year median change
    calib = np.concatenate([[0.0], np.cumsum(d)])
    print("estimated cumulative assay offset by screen:", np.round(calib, 4))
    rr, _, _ = evaluate(yh_s, c_s, thr, "reference + assay shift, cohort-calibrated (Thm 8.6a)", calib=calib)
    rows += rr
    det = pd.DataFrame(rows)
    det.round(4).to_csv(os.path.join(OUT, 'routes_detection.csv'), index=False)

    # ---- baseline recovery at the screen where it matters: the first post-change screen of each case
    # simulate() does not return the true baseline, so draw a fresh set of cases here with theta kept
    rows_b = []
    rng2 = np.random.default_rng(20261229)
    th = S.M + S.SB * rng2.standard_normal(200000)
    tau = rng2.uniform(-1.5, 6.5, 200000)
    g = np.maximum(S.G0 + S.SG * rng2.standard_normal(200000), 0.1)
    yv = th[:, None] + g[:, None] * np.clip(TIMES[None, :] - tau[:, None], 0, None) + S.SX * rng2.standard_normal((200000, K))
    kf = (TIMES[None, :] < tau[:, None]).sum(1)
    for k in range(1, K):
        sel = kf == k                                        # first post-change screen is k
        est = R.route_estimates(yv[sel], k, TIMES)
        for key in ["R2", "R3", "R1", "R1+R3", "R1+R2+R3"]:
            m, v, okk = est[key]
            e = (m - th[sel])[okk if key != "R2" else slice(None)]
            vv = v[okk if key != "R2" else slice(None)]
            cov = np.mean(np.abs(e) <= 1.96 * np.sqrt(vv)) if len(e) else np.nan
            rows_b.append(dict(first_postchange_screen=k, route=key, n=int(sel.sum()), share_identified=okk.mean() if key != "R2" else 0.0,
                               bias=e.mean() if len(e) else np.nan, rmse=np.sqrt(np.mean(e**2)) if len(e) else np.nan, coverage_95=cov))
    base = pd.DataFrame(rows_b)
    # Route 1 rule failure: a case whose change began before last year's screen. Healthy: rule holds.
    # Cor 8.10 bias-aware interval for Route 1 alone, B from the published growth law
    se1 = S.SX
    # contamination of last year's screen = g * (t_{k-1} - tau)_+ ; given undiagnosed today, t_k - tau < 1.67 y (97.5%)
    B_worst = (S.G0 + 1.96 * S.SG) * 0.67
    B_mod = 1.3 * se1
    cor = []
    # second post-change screen: last year's screen is contaminated
    sel2 = (kf >= 1) & (kf + 1 < K)
    kk = kf[sel2] + 1
    contam = yv[sel2, kk - 1] - th[sel2]
    for B in [0.0, B_mod, B_worst]:
        cA = R.c_alpha(B / se1)
        cov_h = np.mean(np.abs(S.SX * rng2.standard_normal(100000)) <= cA * se1)
        cov_c = np.mean(np.abs(contam) <= cA * se1)
        cor.append(dict(B=round(B, 3), B_over_se=round(B / se1, 2), c_alpha=round(cA, 3), half_width_log=round(cA * se1, 3),
                        coverage_healthy=cov_h, coverage_when_rule_fails=cov_c))
    cor = pd.DataFrame(cor)

    # ---- Thm 8.4: Q between Route 3 and Route 1 (healthy, k >= 2) and in cases at second post-change screen
    yhh = sims["reference"][0]
    qs = []
    for k in range(2, K):
        est = R.route_estimates(yhh, k, TIMES)
        q = R.q_two(*est["R3"][:2], *est["R1"][:2]); qs.append(q)
    qs = np.concatenate(qs)
    qc = []
    for k in range(2, K):
        selk = (kf + 1 == k)
        if selk.sum() == 0: continue
        est = R.route_estimates(yv[selk], k, TIMES)
        qc.append(R.q_two(*est["R3"][:2], *est["R1"][:2]))
    qc = np.concatenate(qc)
    # equality: Q(pooled earlier screens vs today's screen) == z^2 of the data-only pooled rule
    k = 4; est = R.route_estimates(yhh, k, TIMES)
    m, v, _ = est["R1+R3"]
    qtoday = R.q_two(m, v, yhh[:, k], np.full(len(m), S.SX**2))
    z = (yhh[:, k] - m) / np.sqrt(S.SX**2 + v)
    qinfo = dict(Q_size_healthy=np.mean(qs > 3.841), Q_mean_healthy=qs.mean(), Q_power_rule_failure=np.mean(qc > 3.841),
                 max_abs_Q_minus_z2=np.max(np.abs(qtoday - z**2)))

    # ---- Thm 8.2 / Lemma 8.1 on the assay shift: unknowns (theta_i, c, d_i); d = her tumour rise
    rows_j = [[1, 0, 0]] * 3 + [[1, 1, 1]]                   # 3 old screens (old lot), today's (new lot)
    J_own = np.array(rows_j, float)
    ncoh = 1000
    Jc = np.zeros((ncoh * 2, 3 + ncoh))
    for i in range(ncoh):
        Jc[2 * i, 3 + i] = 1; Jc[2 * i + 1, 3 + i] = 1; Jc[2 * i + 1, 1] = 1
    J_pool = np.vstack([np.hstack([J_own, np.zeros((4, ncoh))]), Jc])
    W_own = np.eye(4) / S.SX**2; W_pool = np.eye(J_pool.shape[0]) / S.SX**2
    order = [2, 0, 1]
    info = dict(info_d_own_only=eff(J_own[:, order], W_own),
                info_d_cohort_only=0.0,
                info_d_pooled=eff(J_pool[:, order + list(range(3, 3 + ncoh))], W_pool),
                info_d_if_c_known=eff(np.delete(J_own, 1, axis=1)[:, [1, 0]], W_own))
    pd.Series({**qinfo, **info}).to_csv(os.path.join(OUT, 'routes_theory_checks.csv'))
    base.round(4).to_csv(os.path.join(OUT, 'routes_baseline_recovery.csv'), index=False)
    cor.round(4).to_csv(os.path.join(OUT, 'routes_cor810.csv'), index=False)
    return det, base, cor, qinfo, info


if __name__ == "__main__":
    out = main()
    for o in out: print(o)
