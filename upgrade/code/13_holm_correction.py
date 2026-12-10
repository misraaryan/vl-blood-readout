"""Holm correction across all paired DeLong tests reported in the robustness results.

Family = every paired DeLong test in FG_suo_weighted_and_paired_delong.csv (excluding the
Benin rows, which are the exclusion cohort and not a test) and in E_new_mimic_cohorts.csv.
Writes results/H_delong_holm.csv.
"""
import os
import pandas as pd

U = os.path.join(os.path.dirname(__file__), "..", "results")
fg = pd.read_csv(os.path.join(U, "FG_suo_weighted_and_paired_delong.csv"))
fg = fg[~fg["fold"].str.contains("NOT a test")]
a = pd.DataFrame({"source": "FG", "cohort_or_fold": fg["fold"], "comparison": fg["comparison"],
                  "comparator": fg["comparator"], "signature_AUC": fg["signature_AUC"],
                  "comparator_AUC": fg["comparator_AUC"], "delong_p": fg["delong_p"]})
e = pd.read_csv(os.path.join(U, "E_new_mimic_cohorts.csv"))
sig = e[e["score"] == "frozen 40-gene signature"].set_index(["cohort", "comparison"])["AUC"]
e = e[e["delong_p_vs_signature"].notna()]
b = pd.DataFrame({"source": "E", "cohort_or_fold": e["cohort"], "comparison": e["comparison"],
                  "comparator": e["score"],
                  "signature_AUC": [sig.get((c, k)) for c, k in zip(e["cohort"], e["comparison"])],
                  "comparator_AUC": e["AUC"], "delong_p": e["delong_p_vs_signature"]})
d = pd.concat([a, b], ignore_index=True).sort_values("delong_p", kind="mergesort").reset_index(drop=True)
m = len(d)
adj, run = [], 0.0
for i, p in enumerate(d["delong_p"]):
    run = max(run, min(1.0, (m - i) * p))
    adj.append(run)
d["holm_p"] = [round(x, 4) for x in adj]
d["n_tests"] = m
d.to_csv(os.path.join(U, "H_delong_holm.csv"), index=False)
print(m, "tests")
print(d.head(30).to_string())
