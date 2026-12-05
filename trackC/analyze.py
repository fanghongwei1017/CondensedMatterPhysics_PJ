#!/usr/bin/env python3
"""Analysis of the collected Track C data: prints every number quoted in the paper and writes them to a JSON file.

    python trackC/analyze.py                 # reads data/C, writes data/C/C_analysis.json
    python trackC/analyze.py --data DIR --out FILE.json

Nothing is recomputed from Hamiltonians here; the inputs are the collected files (and, for the comparison with
the Born mass, the clean scan written by run_clean_scan.py). All uncertainties other than standard errors are
bootstraps over disorder samples with a fixed seed, so two runs give identical output. About one minute.
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import analysis as A, collecting, merging, model, spectral  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
M_MAIN, M_BENCH = 2.2, -1.0
SIGN = {"s0": +1, "sz": +1, "sx": -1, "sy": -1}   # s_D: commuting disorder lowers the mass, anticommuting raises it


def f(x, nd=4):
    return None if x is None or not np.isfinite(x) else round(float(x), nd)


def section(title):
    print(f"\n{'=' * 8} {title} {'=' * 8}")


def integrity(data_dir):
    section("inputs")
    files = sorted(glob.glob(os.path.join(data_dir, "C_marker_s*_L*.npz")) + glob.glob(os.path.join(data_dir, "C_spec_*.npz")))
    out = dict(files=len(files), samples={}, code_versions=set())
    worst_sum, closest = 0.0, np.inf
    total, off_rule, not_finite, filling = dict(marker=0, spec=0), 0, 0, {}
    for path in files:
        p, a = collecting.load(path)
        out["code_versions"].update(p["code_version"].split())
        n = a["nsamp"][a["W"] > 0]
        out["samples"][os.path.basename(path)] = [int(n.min()), int(n.max())]
        fin = merging.finished(a)
        kind, L = p["disorder"], int(p["L"])
        total[p["quantity"]] += int(fin.sum())
        off_rule += sum(not np.array_equal(a["seeds"][i, s], model.seed_entropy(kind, a["W"][i], s, L))
                        for i, s in zip(*np.nonzero(fin)))
        not_finite += sum(int((~np.isfinite(a[key][fin])).sum()) for key in merging.PER_SAMPLE[p["quantity"]])
        if p["quantity"] == "marker":
            worst_sum = max(worst_sum, float(np.nanmax(np.abs(a["csum"]))))
            closest = min(closest, float(np.nanmin(a["etop"])))
            label = f"{kind}, m = {p['m']:g}"
            filling[label] = max(filling.get(label, 0), int(np.max(np.abs(a["nocc"][fin] - L * L))))
    out["code_versions"] = sorted(out["code_versions"])
    out["max_abs_marker_sum"], out["min_distance_occupied_level_to_EF"] = worst_sum, closest
    out.update(samples_total=total, seeds_off_rule=int(off_rule), values_not_finite=int(not_finite),
               max_abs_occupation_minus_half_filling=filling)
    print(f"{len(files)} files; code versions {out['code_versions']}")
    print(f"{total['marker']} marker samples and {total['spec']} spectral samples; seeds that do not follow the rule: {off_rule}; "
          f"values that are not finite: {not_finite}")
    print(f"largest |sum of the marker over a sample| = {worst_sum:.1e}; smallest E_F - E_top = {closest:.1e}")
    print("largest |N_occ - L^2| over the samples: " + "; ".join(f"{k}: {v}" for k, v in filling.items()))
    return out


def main_marker(data_dir):
    out = {}
    for kind in ("s0", "sz"):
        fams = A.find(data_dir, "marker", kind, M_MAIN)
        sizes = list(fams)
        st = {L: A.marker_stats(fams[L][1]) for L in sizes}
        W = st[sizes[0]]["W"]
        slopes = A.size_slopes(fams)
        section(f"bulk marker, m = {M_MAIN:g}, D = {kind}: mean(SEM) per size, size slope d cbar/d ln L, sample sd")
        print("     W   " + "".join(f"L={L:<15d}" for L in sizes) + " slope (sigma)        sd: " + "  ".join(f"L={L}" for L in sizes))
        table = []
        for i, w in enumerate(W):
            cells = "  ".join(f"{st[L]['mean'][i]:+.4f}({st[L]['sem'][i]:.4f})" if np.isfinite(st[L]["sem"][i])
                              else f"{st[L]['mean'][i]:+.4f}(  --  )" for L in sizes)
            sl, er = slopes[i, 1], slopes[i, 2]
            tail = f"{sl:+.3f}+-{er:.3f} ({sl / er:+5.1f})" if np.isfinite(sl) else " " * 22
            sds = "  ".join(f"{st[L]['sd'][i]:.3f}" if np.isfinite(st[L]["sd"][i]) else "  -- " for L in sizes)
            print(f"{w:6.2f}  {cells}  {tail}   {sds}")
            table.append(dict(W=f(w, 2), **{f"L{L}": [f(st[L]["mean"][i], 5), f(st[L]["sem"][i], 5), f(st[L]["sd"][i], 4),
                                                      f(st[L]["median"][i], 5)] for L in sizes},
                              slope=[f(sl), f(er)]))
        plateau = {}
        for L in sizes:
            i = int(np.nanargmin(st[L]["mean"]))
            plateau[f"L{L}"] = dict(W=f(W[i], 2), cbar=f(st[L]["mean"][i]), sem=f(st[L]["sem"][i]), median=f(st[L]["median"][i]),
                                    W_below_minus_0p9=[f(w, 2) for w in W[st[L]["mean"] < -0.9]])
            print(f"plateau L = {L}: cbar = {st[L]['mean'][i]:+.4f} +- {st[L]['sem'][i]:.4f} at W = {W[i]:g} (median "
                  f"{st[L]['median'][i]:+.4f}); cbar < -0.9 for W in {plateau[f'L{L}']['W_below_minus_0p9']}")
        onset = A.slope_zero(fams, 2.0, 3.0, tag=20 + (kind == "sz"))
        print(f"onset: size slope changes sign at W = {onset['W']:.3f} (bootstrap 68 %: {onset['lo']:.3f}..{onset['hi']:.3f}; "
              f"between the grid points {onset['bracket']}; unique in {onset['unique']:.0%} of resamples)")
        at_zero = {L: float(np.interp(onset["W"], st[L]["W"], st[L]["mean"])) for L in sizes}
        print("onset: marker at that point (linear interpolation in W): " + ", ".join(f"L = {L}: {v:+.3f}" for L, v in at_zero.items()))
        qh = A.scaling_fit(fams, 2.0, 3.0, order=3, B=0, grid=np.linspace(2.0, 3.0, 41))
        print(f"onset, scaling fit W 2-3, order 3, nu = {qh['nu']}: chi2/dof = {qh['chi2']:.1f}/{qh['dof']} (p = {qh['p']:.0e}): "
              f"the scaling form with the quantum Hall exponent does not describe the onset at these sizes")
        res = dict(table=table, plateau=plateau, onset=onset, onset_marker={f"L{L}": f(v) for L, v in at_zero.items()},
                   onset_scaling_fit=dict(window=qh["window"], order=qh["order"], nu=qh["nu"], wc=f(qh["wc"]), chi2=f(qh["chi2"], 2),
                                          dof=qh["dof"], p=qh["p"]))
        if kind == "s0":
            exit_zero = A.slope_zero(fams, 6.25, 8.0, tag=30)
            fits = [A.scaling_fit(fams, 6.0, 8.5, order=3, tag=31, grid=np.linspace(6.0, 8.5, 51)),
                    A.scaling_fit(fams, 6.0, 8.5, order=2, tag=32, grid=np.linspace(6.0, 8.5, 51)),
                    A.scaling_fit(fams, 6.25, 8.0, order=2, tag=33, grid=np.linspace(6.0, 8.5, 51))]
            print(f"exit: size slope changes sign at W = {exit_zero['W']:.3f} (68 %: {exit_zero['lo']:.3f}..{exit_zero['hi']:.3f}; "
                  f"unique in {exit_zero['unique']:.0%} of resamples)")
            for r in fits:
                print(f"exit, scaling fit W {r['window'][0]:g}-{r['window'][1]:g}, order {r['order']}, nu = {r['nu']}: W_c = {r['wc']:.3f} +- "
                      f"{r['sd']:.3f} (68 %: {r['lo']:.3f}..{r['hi']:.3f}), chi2/dof = {r['chi2']:.1f}/{r['dof']} (p = {r['p']:.2f}), F(0) = {r['F0']:+.3f}")
            res.update(exit_slope_zero=exit_zero, exit_fits=fits)
        else:
            sig = slopes[(slopes[:, 0] >= 5.5) & np.isfinite(slopes[:, 1])]
            worst = float(np.max(np.abs(sig[:, 1] / sig[:, 2])))
            print(f"exit: no size dependence beyond {worst:.1f} sigma at any W >= 5.5")
            res.update(exit_max_slope_sigma=f(worst, 2))
        out[kind] = res
    # anticommuting disorder
    section(f"bulk marker, m = {M_MAIN:g}, D = sx and sy")
    res = {}
    for kind in ("sx", "sy"):
        fams = A.find(data_dir, "marker", kind, M_MAIN)
        res[kind] = dict(max_abs_mean=f(max(float(np.nanmax(np.abs(A.marker_stats(a)["mean"]))) for _, a in fams.values()), 5),
                         max_abs_single_sample=f(max(float(np.nanmax(np.abs(a["cbar"]))) for _, a in fams.values()), 5),
                         min_gap_to_EF=f(min(float(np.nanmin(a["etop"])) for _, a in fams.values()), 3),
                         sizes=list(fams))
        strong = max(float(np.max(np.abs(A.marker_stats(a)["mean"][a["W"] >= 4.0]))) for _, a in fams.values())
        res[kind]["max_abs_mean_W_ge_4"] = f(strong, 6)
        print(f"{kind} (L = {list(fams)}): largest |mean cbar| = {res[kind]['max_abs_mean']}, largest single-sample |cbar| = "
              f"{res[kind]['max_abs_single_sample']}, smallest E_F - E_top = {res[kind]['min_gap_to_EF']}; "
              f"largest |mean cbar| for W >= 4: {strong:.1e}")
    sx, sy = A.find(data_dir, "marker", "sx", M_MAIN)[24][1], A.find(data_dir, "marker", "sy", M_MAIN)[24][1]
    a_, b_ = A.marker_stats(sx), A.marker_stats(sy)
    z = (a_["mean"][1:] - b_["mean"][1:]) / np.hypot(a_["sem"][1:], b_["sem"][1:])
    res["sx_vs_sy_L24_max_abs_z"] = f(float(np.max(np.abs(z))), 2)
    print(f"sx against sy at L = 24: largest |difference of the means| / combined SEM = {np.max(np.abs(z)):.2f} over {z.size} values of W")
    out["anticommuting"] = res
    return out


def benchmark(data_dir):
    fams = A.find(data_dir, "marker", "s0", M_BENCH)
    sizes = list(fams)
    st = {L: A.marker_stats(fams[L][1]) for L in sizes}
    slopes = A.size_slopes(fams)
    section(f"benchmark, m = {M_BENCH:g}, D = s0: mean(SEM), size slope")
    print("     W   " + "".join(f"L={L:<15d}" for L in sizes) + " slope (sigma)")
    table = []
    for i, w in enumerate(st[sizes[0]]["W"]):
        sl, er = slopes[i, 1], slopes[i, 2]
        print(f"{w:6.2f}  " + "  ".join(f"{st[L]['mean'][i]:+.4f}({st[L]['sem'][i]:.4f})" for L in sizes) + f"  {sl:+.3f}+-{er:.3f} ({sl / er:+5.1f})")
        table.append(dict(W=f(w, 2), **{f"L{L}": [f(st[L]["mean"][i], 5), f(st[L]["sem"][i], 5)] for L in sizes}, slope=[f(sl), f(er)]))
    samples = {f"L{L}": int(st[L]["n"].min()) for L in sizes}
    main_fit = A.benchmark_fit(data_dir)
    grid = np.linspace(5.4, 7.0, 41)
    variants = [("quadratic", A.scaling_fit(fams, 5.0, 7.0, order=2, tag=11, grid=grid)),
                ("W 5.5-6.5, quadratic", A.scaling_fit(fams, 5.5, 6.5, order=2, tag=12, grid=grid)),
                ("nu = 2.0", A.scaling_fit(fams, 5.0, 7.0, order=3, nu=2.0, tag=13, grid=grid)),
                ("nu = 3.2", A.scaling_fit(fams, 5.0, 7.0, order=3, nu=3.2, tag=14, grid=grid)),
                ("without L = 16", A.scaling_fit(fams, 5.0, 7.0, order=3, sizes=[L for L in sizes if L > 16], tag=15, grid=grid)),
                ("without L = 40", A.scaling_fit(fams, 5.0, 7.0, order=3, sizes=[L for L in sizes if L < 40], tag=16, grid=grid))]
    wc_pub, err_pub = A.WC_PUBLISHED
    print(f"scaling fit (all sizes, W 5-7, cubic, nu = {A.NU_QH}): W_c = {main_fit['wc']:.3f} +- {main_fit['sd']:.3f} "
          f"(68 %: {main_fit['lo']:.3f}..{main_fit['hi']:.3f}), chi2/dof = {main_fit['chi2']:.1f}/{main_fit['dof']} (p = {main_fit['p']:.2f}), "
          f"F(0) = {main_fit['F0']:+.3f}")
    for name, r in variants:
        print(f"   variant {name:22s}: W_c = {r['wc']:.3f} +- {r['sd']:.3f}, chi2/dof = {r['chi2']:.1f}/{r['dof']}, F(0) = {r['F0']:+.3f}")
    spread = [r["wc"] for _, r in variants] + [main_fit["wc"]]
    dev = (main_fit["wc"] - wc_pub) / np.hypot(main_fit["sd"], err_pub)
    print(f"variants span {min(spread):.3f}..{max(spread):.3f}; published {wc_pub} +- {err_pub}: difference {main_fit['wc'] - wc_pub:+.3f} = {dev:+.1f} combined sigma")
    return dict(table=table, samples=samples, fit=main_fit, variants=[dict(name=n, **r) for n, r in variants],
                variant_range=[f(min(spread), 3), f(max(spread), 3)], published=dict(wc=wc_pub, err=err_pub, source="arXiv:2606.03426"),
                deviation_sigma=f(dev, 2))


def born(data_dir):
    path = glob.glob(os.path.join(data_dir, "C_marker_clean_m*_E0_L24.npz"))
    I = A.born_integral(M_MAIN)
    w_born = float(np.sqrt(12.0 * (M_MAIN - 2.0) / I))
    section("first-order Born mass")
    print(f"I({M_MAIN:g}) = {I:.5f}; mbar = 2 at W = {w_born:.4f} for s0, sz")
    out = dict(I=f(I, 5), W_onset_born=f(w_born), rows={})
    if not path:
        print("(no clean scan in the data directory: run trackC/run_clean_scan.py for the comparison)")
        return out
    p, c = collecting.load(path[0])
    print(f"clean scan {os.path.basename(path[0])}: marker at m = 2 (L = 24): {float(np.interp(2.0, c['m'], c['cbar'])):+.4f}")
    out["clean_cbar_at_m2_L24"] = f(float(np.interp(2.0, c["m"], c["cbar"])))
    print("  D     W     cbar(L=24)        mbar     clean cbar(mbar)   ratio")
    for kind in ("s0", "sz", "sx", "sy"):
        st = A.marker_stats(A.find(data_dir, "marker", kind, M_MAIN)[24][1])
        rows = []
        for w, y, s in zip(st["W"], st["mean"], st["sem"]):
            mbar = M_MAIN - SIGN[kind] * w * w / 12.0 * I
            if w == 0 or not c["m"][0] <= mbar <= c["m"][-1] or w > 3.0:
                continue
            ref = float(np.interp(mbar, c["m"], c["cbar"]))
            rows.append(dict(W=f(w, 2), cbar=f(y, 5), sem=f(s, 5), mbar=f(mbar), clean=f(ref, 5), ratio=f(y / ref, 3)))
            print(f"  {kind}  {w:5.2f}  {y:+.5f}({s:.5f})  {mbar:.4f}  {ref:+.5f}          {y / ref:.3f}")
        out["rows"][kind] = rows
    return out


def bulk_region(data_dir):
    section("dependence of the plateau value on the averaging block (L = 40; default block: central 20 x 20)")
    out = {}
    for kind, w in (("sz", 4.5), ("s0", 4.0), ("s0", 7.0)):
        p, a = A.find(data_dir, "marker", kind, M_MAIN)[40]
        i = int(np.flatnonzero(a["W"] == w)[0])
        rows = A.bulk_region_dependence(a, 40, i, margins=(4, 6, 8, 10, 12, 14, 16))
        out[f"{kind}_W{w:g}"] = [dict(margin=m_, block=b_, mean=f(mu, 5), sem=f(se, 5)) for m_, b_, mu, se in rows]
        print(f"{kind}, W = {w:g}: " + "  ".join(f"{b_}x{b_}: {mu:+.4f}({se:.4f})" for m_, b_, mu, se in rows))
    return out


def spectra(data_dir):
    out = {}
    for kind in ("s0", "sz"):
        fams = A.find(data_dir, "spec", kind, M_MAIN, pbc=True)
        sizes = list(fams)
        W = fams[sizes[0]][1]["W"]
        R = {L: A.ratio_stats(fams[L][1]["evals"], symmetric=(kind == "sz")) for L in sizes}
        x = np.log(np.array(sizes, dtype=float))
        section(f"levels nearest E_F, m = {M_MAIN:g}, D = {kind}, periodic: <r>(SEM x 1000), its size slope, IPR exponent D2")
        print("     W   " + "".join(f"L={L:<10d}" for L in sizes) + " d<r>/d ln L (sigma)    D2 (common energy window)   window |E| <"
              + f"   lowest |E|, L={sizes[-1]}")
        rows = []
        d2_table = A.ipr_exponent_table(fams, kind)
        low = {L: A.lowest_level(fams[L][1]["evals"]) for L in sizes}
        for i, w in enumerate(W):
            sl, er = A.weighted_line(x, [R[L][0][i] for L in sizes], [R[L][1][i] for L in sizes])
            d2 = d2_table[i]
            print(f"{w:6.2f}  " + "  ".join(f"{R[L][0][i]:.3f}({R[L][1][i] * 1e3:2.0f})" for L in sizes)
                  + f"  {sl:+.3f}+-{er:.3f} ({sl / er:+5.1f})   {d2['D2']:+.2f} +- {d2['err']:.2f}              {d2['e0']:.4f}"
                  + f"         {low[sizes[-1]][i]:.1e}")
            rows.append(dict(W=f(w, 2), r={f"L{L}": [f(R[L][0][i]), f(R[L][1][i])] for L in sizes}, r_slope=[f(sl), f(er)],
                             D2=[f(d2["D2"], 3), f(d2["err"], 3)], e0=f(d2["e0"], 5), typ_ipr=[f(v, 6) for v in d2["typ"]],
                             lowest_absE={f"L{L}": f(low[L][i], 7) for L in sizes}))
        # does the exponent change with size? exponent of each pair of neighbouring sizes, inside the window of all sizes
        pairs = [sizes[j:j + 2] for j in range(len(sizes) - 1)]
        print("exponent between neighbouring sizes (energy window of all sizes) and its change with size:")
        print("     W   " + "".join(f"D2({a_},{b_})       " for a_, b_ in pairs) + "change (sigma)")
        changes = []
        for i, w in enumerate(W):
            if w < 5.5:
                continue
            pr = [A.ipr_exponent(fams, i, sizes=pair, e0=d2_table[i]["e0"], tag=400 + 4 * i + j + 200 * (kind == "sz"))
                  for j, pair in enumerate(pairs)]
            change, cerr = pr[-1]["D2"] - pr[0]["D2"], float(np.hypot(pr[-1]["err"], pr[0]["err"]))
            changes.append((w, change, cerr))
            print(f"{w:6.2f}  " + "  ".join(f"{q['D2']:+.2f} +- {q['err']:.2f}" for q in pr) + f"   {change:+.2f} +- {cerr:.2f} ({change / cerr:+4.1f})")
            rows[i]["D2_pairs"] = dict(pairs=pairs, D2=[[f(q["D2"], 3), f(q["err"], 3)] for q in pr], change=[f(change, 3), f(cerr, 3)])
        changes, pooled = np.array(changes), {}
        for lo, hi in ((6.0, 10.0), (9.0, 12.0)):   # the samples at different W are independent
            sel = changes[(changes[:, 0] >= lo) & (changes[:, 0] <= hi)]
            wgt = 1.0 / sel[:, 2] ** 2
            mu, er = float((wgt * sel[:, 1]).sum() / wgt.sum()), float(1.0 / np.sqrt(wgt.sum()))
            pooled[f"W{lo:g}-{hi:g}"] = dict(mean=f(mu, 3), err=f(er, 3), values=int(len(sel)))
            print(f"weighted mean of the change over {lo:g} <= W <= {hi:g} ({len(sel)} values of W): {mu:+.3f} +- {er:.3f} ({mu / er:+.1f})")
        d2s = np.array([(r["W"], r["D2"][0], r["D2"][1]) for r in rows])
        strong = d2s[d2s[:, 0] >= 5.5]
        ipk = int(np.argmax(strong[:, 1]))
        above1 = strong[strong[:, 1] > 1.0][:, 0]
        print(f"largest D2 = {strong[ipk, 1]:.2f} +- {strong[ipk, 2]:.2f} at W = {strong[ipk, 0]:g}; D2 > 1 for W in {[float(v) for v in above1]}")
        out[kind] = dict(rows=rows, D2_peak=dict(W=f(strong[ipk, 0], 2), D2=f(strong[ipk, 1], 3), err=f(strong[ipk, 2], 3)),
                         W_with_D2_above_1=[float(v) for v in above1], sizes=sizes, D2_pair_change_pooled=pooled)
    print(f"\nreference values of <r>: Poisson {spectral.R_POISSON:.4f}, GUE {spectral.R_GUE}")
    return out


def dos(data_dir):
    section("density of states per state on fixed |E| bins (three sizes pooled above their level spacing)")
    out = {}
    for kind in ("s0", "sz"):
        fams = A.find(data_dir, "spec", kind, M_MAIN, pbc=True)
        for w in (7.0, 8.0, 10.0, 12.0):
            r = A.dos_log_fit(A.dos_curves(fams, w))
            out[f"{kind}_W{w:g}"] = dict(slope_per_lnE=f(r["slope"], 4), err=f(r["err"], 4), E_range=[f(r["E_lo"], 5), f(r["E_hi"], 5)],
                                         bins=r["bins"], rho_low=f(r["rho_lo"], 3), rho_high=f(r["rho_hi"], 3))
            print(f"{kind}, W = {w:4.1f}: d rho / d ln|E| = {r['slope']:+.5f} +- {r['err']:.5f} ({r['slope'] / r['err']:+5.1f} sigma) over "
                  f"{r['E_lo']:.1e} < |E| < {r['E_hi']:.1e} ({r['bins']} bins); rho from {r['rho_hi']:.3f} (largest |E|) to {r['rho_lo']:.3f} (smallest)")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(REPO, "data", "C"))
    ap.add_argument("--out", default=None, help="JSON file (default: <data>/C_analysis.json)")
    args = ap.parse_args()
    if not glob.glob(os.path.join(args.data, "C_marker_s0_m2.2_E0_L*.npz")):
        print(f"no collected files in {args.data}")
        return 1
    res = dict(seed=A.SEED, nu_quantum_hall=A.NU_QH,
               inputs=integrity(args.data), main=main_marker(args.data), benchmark=benchmark(args.data),
               born=born(args.data), bulk_region=bulk_region(args.data), spectra=spectra(args.data), dos=dos(args.data))
    out = args.out or os.path.join(args.data, "C_analysis.json")
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"\nwrote {collecting.rel(out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
