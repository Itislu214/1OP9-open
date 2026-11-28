#!/usr/bin/env bash
# =============================================================================
# Phase 5a-fix — PBC 修正后重算：trjconv -center -pbc mol → 重算 RMSD/Rg/RMSF
# （hbond/mindist 本就 PBC-aware 无需重算；能量与温度无关）
# 覆盖 analysis.ndx 同组序：0 Protein 1 Backbone 2 VHH 3 AG 4 VHH_CA 5 AG_CA 6 H3_CA
# 幂等：以 analysis/summary.json 里 pbc_fixed 标记跳过。用法：
# bash /mnt/workspace/remote/phase5_fix_pbc.sh
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
say(){ echo; echo "########## [PHASE5fix] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE5fix-FAIL] $*"; exit 1; }
GMX=${GMX:-$(command -v gmx || true)}
[ -n "$GMX" ] && [ -x "$GMX" ] || GMX="$ROOT/mamba/envs/gmx/bin/gmx"

read -r H3S H3E < <(python3 - <<'PY'
import re
seq = "".join(l.strip() for l in open("/mnt/workspace/AbAg_1OP9/input/vhh.fasta") if not l.startswith(">"))
m = re.search(r"C([^C]{5,25})WG[GAQ]", seq[-40:])
print(len(seq) - 40 + m.start(1) + 1, len(seq) - 40 + m.end(1))
PY
) || die "H3 motif 解析失败"

gen_index(){ python3 - "$1" "$2" "$3" "$4" <<'PY'
import sys, os
gro, ndx, h3s, h3e = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
lines = open(gro).read().splitlines()
n = int(lines[1].split()[0]); atoms = lines[2:2+n]
SOLVENT = {"SOL","WAT","HOH","NA","CL","K","MG","ZN","CAL"}
def parse(i):
    l = atoms[i]; return l[0:5].strip(), l[5:10].strip(), l[10:15].strip()
vhh_end = None
for i in range(n):
    if parse(i)[2] in ("OC1","OC2"):
        key = parse(i)[0]+parse(i)[1]; vhh_end = i
        while vhh_end+1 < n and parse(vhh_end+1)[0]+parse(vhh_end+1)[1] == key:
            vhh_end += 1
        break
prot_end = next((i for i in range(n) if parse(i)[1] in SOLVENT), n)
def blocks(lo, hi):
    out=[]
    for i in range(lo,hi):
        k = parse(i)[0]+parse(i)[1]
        if out and out[-1][2]==k: out[-1][1].append(i)
        else: out.append([len(out)+1,[i],k])
    return out
vb, ab = blocks(0, vhh_end+1), blocks(vhh_end+1, prot_end)
def ca_of(b):
    for i in b[1]:
        if parse(i)[2]=="CA": return i
prot = [i+1 for i in range(prot_end)]
bb = [i+1 for i in range(prot_end) if parse(i)[2] in ("N","CA","C","O")]
if os.path.exists(ndx): os.remove(ndx)
def wr(name, lst):
    with open(ndx,"a") as f:
        f.write("[ %s ]\n"%name)
        for k in range(0,len(lst),15):
            f.write(" ".join(str(x) for x in lst[k:k+15])+"\n")
wr("Protein",prot); wr("Backbone",bb)
wr("VHH",[i+1 for i in range(vhh_end+1)]); wr("AG",[i+1 for i in range(vhh_end+1,prot_end)])
wr("VHH_CA",[c+1 for b in vb if (c:=ca_of(b)) is not None])
wr("AG_CA",[c+1 for b in ab if (c:=ca_of(b)) is not None])
wr("H3_CA",[c+1 for b in vb if h3s<=b[0]<=h3e and (c:=ca_of(b)) is not None])
PY
}

for D in "$ROOT"/gromacs/candidate_*/; do
    CAND=$(basename "$D"); A="$D/analysis"; mkdir -p "$A"
    [ -f "$A/md_center.xtc" ] && { echo "-- skip $CAND"; continue; }
    say "$CAND PBC 修正"
    cd "$D"
    [ -f "$A/analysis.ndx" ] || gen_index md_10ns.gro "$A/analysis.ndx" "$H3S" "$H3E" || die "$CAND index"
    printf "0\n0\n" | "$GMX" trjconv -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" \
        -o "$A/md_center.xtc" -center -pbc mol > "$A/trjconv.log" 2>&1 || die "$CAND trjconv"
    printf "1 1\n" | "$GMX" rms -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -o "$A/rmsd_backbone.xvg"  > "$A/rms.log" 2>&1 || die "$CAND rms bb"
    printf "5 4\n" | "$GMX" rms -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -o "$A/rmsd_vhh_agfit.xvg" >> "$A/rms.log" 2>&1 || die "$CAND rms agfit"
    printf "4 6\n" | "$GMX" rms -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -o "$A/rmsd_h3.xvg"        >> "$A/rms.log" 2>&1 || die "$CAND rms h3"
    printf "2\n" | "$GMX" rmsf -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -res -o "$A/rmsf_vhh.xvg"  > "$A/rmsf.log" 2>&1 || die "$CAND rmsf vhh"
    printf "3\n" | "$GMX" rmsf -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -res -o "$A/rmsf_ag.xvg"   >> "$A/rmsf.log" 2>&1 || die "$CAND rmsf ag"
    printf "0\n" | "$GMX" gyrate -s md_10ns.tpr -f "$A/md_center.xtc" -n "$A/analysis.ndx" -o "$A/gyrate.xvg" > "$A/gyrate.log" 2>&1 || die "$CAND gyrate"

    python3 - "$A" "$CAND" <<'PY'
import json, sys, statistics as st
from pathlib import Path
A, CAND = Path(sys.argv[1]), sys.argv[2]
def col(p, i=1):
    return [float(l.split()[i]) for l in open(p) if not l.startswith(("#","@"))]
def stat(v):
    return {"mean": round(st.mean(v),4), "last": round(v[-1],4),
            "min": round(min(v),4), "max": round(max(v),4)} if v else {}
out = json.load(open(A/"summary.json")) if (A/"summary.json").exists() else {"candidate": CAND}
# 只取每个序列后半（2.5ns 后）评估，避免起始失衡期；另存全程
def tail(v, frac=0.5):
    return v[int(len(v)*frac):]
out.update({
  "pbc_fixed": True,
  "rmsd_backbone_nm": stat(col(A/"rmsd_backbone.xvg")),
  "rmsd_backbone_tail_nm": stat(tail(col(A/"rmsd_backbone.xvg"))),
  "rmsd_vhh_agfit_nm": stat(col(A/"rmsd_vhh_agfit.xvg")),
  "rmsd_vhh_agfit_tail_nm": stat(tail(col(A/"rmsd_vhh_agfit.xvg"))),
  "rmsd_h3_nm": stat(col(A/"rmsd_h3.xvg")),
  "gyrate_nm": stat(col(A/"gyrate.xvg")),
})
json.dump(out, open(A/"summary.json","w"), indent=1)
print("summary:", json.dumps(out)[:500])
PY
    cd "$ROOT"
done

say "重合并 CSV"
python3 - <<'PY'
import csv, json, glob
ROOT = "/mnt/workspace/AbAg_1OP9"
rows = []
for f in sorted(glob.glob(f"{ROOT}/gromacs/candidate_*/analysis/summary.json")):
    s = json.load(open(f)); cand = s.pop("candidate")
    flat = {"candidate": cand}
    for k, v in s.items():
        if isinstance(v, dict):
            for kk, vv in v.items(): flat[f"{k}_{kk}"] = vv
        else: flat[k] = v
    rows.append(flat)
cols = []
for r in rows:
    for k in r:
        if k not in cols: cols.append(k)
with open(f"{ROOT}/results/phase5/md_analysis.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print(f"{len(rows)} -> md_analysis.csv")
PY
say "PHASE5fix 完成 ✅"
