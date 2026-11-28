#!/bin/bash
# Phase 6 分阶段驱动：全 6 候选 A → B（并发3）→ C，最后合并 CSV
ROOT=/mnt/workspace/AbAg_1OP9
PY=/mnt/workspace/AbAg_1OP9/venv_cpu/bin/python
export PYTHONPATH=/root/pypkg_local
SP=/mnt/workspace/remote/phase6_stage.py
CANDS="pilot seed_101 seed_102 seed_103 seed_104 seed_105"

st() { # stage cand logtag
  [ -f "$ROOT/results/rosetta_json/$2.$1.json" ] && { echo "skip $1 $2"; return; }
  "$PY" -u "$SP" "$1" "$2" > "$ROOT/logs/p6_$1_$2.log" 2>&1
  echo "done $1 $2 rc=$?"
}

echo "=== STAGE A $(date +%H:%M:%S)"
for c in $CANDS; do st A $c; done

echo "=== STAGE B $(date +%H:%M:%S)"
st B pilot & st B seed_101 & st B seed_102 & wait
st B seed_103 & st B seed_104 & st B seed_105 & wait

echo "=== STAGE C $(date +%H:%M:%S)"
for c in $CANDS; do st C $c; done

"$PY" - <<'EOF'
import json, csv
from pathlib import Path
ROOT = Path("/mnt/workspace/AbAg_1OP9")
rows = []
for f in sorted((ROOT/"results/rosetta_json").glob("*.A.json")):
    c = f.name.split(".")[0]
    try:
        A = json.loads(f.read_text()); B = json.loads((ROOT/"results/rosetta_json"/f"{c}.B.json").read_text())
        C = json.loads((ROOT/"results/rosetta_json"/f"{c}.C.json").read_text())
    except FileNotFoundError:
        print("incomplete:", c); continue
    rows.append({
        "candidate": c, "interface": A["interface"],
        "Rosetta_dG_before": A["before"].get("dG_separated"), "Rosetta_dSASA_before": A["before"].get("dSASA_int"),
        "Rosetta_dG_after": C["after"].get("dG_separated"), "Rosetta_dSASA_after": C["after"].get("dSASA_int"),
        "total_score_before": A["before"].get("total_score"), "total_score_after": C["after"].get("total_score"),
        "relax_scores": ";".join(f"{B[k]:.1f}" for k in sorted(B, key=int)),
    })
out = ROOT/"results/rosetta_scoring.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(out.read_text())
EOF
echo "[PHASE6-STAGE-OK] $(date +%H:%M:%S)"
