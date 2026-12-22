#!/usr/bin/env python3
"""Check the Section 3.10 values against the result tables. Usage: verify_followup.py <results directory>"""
import csv, sys
from pathlib import Path
d = Path(sys.argv[1]); rd = lambda f: list(csv.DictReader(open(d / f)))
pp = rd("colocalization_posteriors.csv"); dg = rd("fit_diagnostics.csv"); va = rd("variant_associations.csv")
M, F, K, C, T = "MVP kidney malignancy", "FinnGen R13 T2D", "Discovery kidney cancer", "Discovery ccRCC", "Discovery T2D (DIAMANTE)"
ALL = "All shared variants"; n = 0
def ck(label, got, want):
    global n; n += 1
    if got != want: sys.exit(f"FAIL {label}: {got} != {want}")
def h4(a, b, method, p12, effects):
    x = [r for r in pp if (r["trait_1"], r["trait_2"], r["panel"], r["method"]) == (a, b, ALL, method) and float(r["p12"]) == p12
         and int(r["max_effects"]) == effects and r["signal_2"] in ("", "1")]
    assert len(x) == 1; return x[0]
for a, b, method, L, lo, hi, call in [
    (M, F, "coloc.abf", 1, "0.769", "0.943", "not met"), (M, F, "SuSiE-coloc", 5, "0.792", "0.950", "not met"),
    (K, "WHRadjBMI", "coloc.abf", 1, "0.916", "0.982", "met"), (C, "WHRadjBMI", "coloc.abf", 1, "0.924", "0.984", "met"),
    (C, "WHR", "coloc.abf", 1, "0.903", "0.979", "met"), (K, "WHR", "coloc.abf", 1, "0.898", "0.978", "not met"),
    (T, "WHR", "coloc.abf", 1, "0.853", "0.967", "not met"), (T, "WHRadjBMI", "coloc.abf", 1, "0.832", "0.961", "not met"),
    (M, "WHR", "coloc.abf", 1, "0.839", "0.963", "not met"), (M, "WHRadjBMI", "coloc.abf", 1, "0.844", "0.964", "not met")]:
    x, y = h4(a, b, method, 1e-6, L), h4(a, b, method, 5e-6, L)
    ck(f"{a} x {b} {method} 1e-6", f"{float(x['PP.H4']):.3f}", lo); ck(f"{a} x {b} {method} 5e-6", f"{float(y['PP.H4']):.3f}", hi)
    ck(f"{a} x {b} {method} criterion", x["two_prior_criterion"], call)
ck("shared variants", h4(M, F, "coloc.abf", 5e-6, 1)["variants"], "2738")
x = [r for r in dg if r["trait_1"] == M and r["trait_2"] == F]
ck("filtered variants", sorted({r["abf_variants"] for r in x}), ["2652", "2738"])
ck("credible sets", {(r["primary_set_size_1"], r["primary_set_size_2"], r["primary_set_overlap"]) for r in x}, {("18", "24", "16")})
ck("convergence", {r["converged_1"] + r["converged_2"] for r in dg}, {"TRUETRUE"})
second = [float(r["PP.H3"]) for r in pp if r["signal_2"] == "2"]
ck("second WHRadjBMI signal", len(second) == 16 and min(second) > 0.999, True)
ck("BMI gate", {(r["regional_gate"], f"{float(r['min_p_2']):.2e}") for r in dg if r["trait_2"] == "BMI"}, {("fail", "1.01e-04")})
v = {(r["trait"], r["rsid"]): r for r in va}
for t, want in ((K, "9.69e-05"), (F, "5.99e-05"), ("European T2DGGI T2D", "1.58e-06")):
    ck(f"rs9668810 {t}", f"{float(v[t, 'rs9668810']['p']):.2e}", want)
    ck(f"rs9668810 direction {t}", float(v[t, "rs9668810"]["beta"]) * float(v["WHRadjBMI", "rs9668810"]["beta"]) > 0, True)
ck("r2", v["WHR", "rs9668810"]["r2_with_rs11048456"], "0.015")
for t in (M, F, K, C, T, "WHR", "WHRadjBMI"):
    for rs in ("rs11534749", "rs1872992", "rs7132434", "rs12814794", "rs11048456"): ck(f"direction {t} {rs}", float(v[t, rs]["beta"]) > 0, True)
print(f"{n} of {n} checks passed")
