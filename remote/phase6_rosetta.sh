#!/bin/bash
# Phase 6：Rosetta FastRelax(§10.3) + InterfaceAnalyzer(§11.1)，6 候选并行。
# 用法: bash phase6_rosetta.sh <pyrosetta_env_python>
set -u
ROOT=/mnt/workspace/AbAg_1OP9
PY=${1:?need pyrosetta env python path}
export PYTHONPATH=/mnt/workspace/pyrosetta-pkg/lib/python3.11/site-packages
mkdir -p "$ROOT/logs" "$ROOT/results/rosetta_json"

pids=()
for pdb in "$ROOT"/scoring/*.pdb; do
  c=$(basename "$pdb" .pdb)
  log="$ROOT/logs/phase6_${c}.log"
  [ -f "$ROOT/results/rosetta_json/${c}.json" ] && { echo "skip $c (done)"; continue; }
  echo "start $c -> $log"
  "$PY" /mnt/workspace/remote/phase6_rosetta.py "$pdb" > "$log" 2>&1 &
  pids+=($!)
done
[ ${#pids[@]} -eq 0 ] && echo "nothing to run"
for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p"; done
rc=$?
echo "all relax/analyze finished rc=$rc"

"$PY" - <<'EOF'
import json, csv
from pathlib import Path
ROOT = Path("/mnt/workspace/AbAg_1OP9")
rows = []
for f in sorted((ROOT/"results/rosetta_json").glob("*.json")):
    r = json.loads(f.read_text())
    b, a = r["before"], r["after"]
    rows.append({
        "candidate": r["candidate"],
        "Rosetta_dG_before": b.get("dG_separated"), "Rosetta_dSASA_before": b.get("dSASA_int"),
        "Rosetta_dG_after": a.get("dG_separated"), "Rosetta_dSASA_after": a.get("dSASA_int"),
        "total_score_before": b.get("total_score"), "total_score_after": a.get("total_score"),
        "relax_nstruct_scores": ";".join(f"{x:.1f}" for x in r["relax_nstruct_scores"]),
        "interface": r["before"]["interface"],
    })
out = ROOT/"results/rosetta_scoring.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(out.read_text())
EOF
echo "[PHASE6-OK]"
