#!/usr/bin/env bash
# =============================================================================
# Phase 5a — MD 轨迹分析（workflow §12.10）：
#   每候选：RMSD(骨架/抗原叠合VHH位姿/H3)、RMSF(双链)、回旋半径、
#           链间氢键、链间最小距离、温度/压力/能量稳定性
#   index 由 .gro 直接生成（链边界=VHH C端OC1/OC2 与溶剂起点；残基编号有重叠不可用）
#   产出 gromacs/<cand>/analysis/*.xvg + summary.json → results/phase5/
# 幂等：已有 summary.json 的候选跳过。CPU/GPU 实例均可跑。
# 用法：bash /mnt/workspace/remote/phase5_analysis.sh
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
say(){ echo; echo "########## [PHASE5a] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE5a-FAIL] $*"; exit 1; }

say "定位 gmx"
GMX=${GMX:-$(command -v gmx || true)}
[ -n "$GMX" ] && [ -x "$GMX" ] || GMX="$ROOT/mamba/envs/gmx/bin/gmx"
if [ -z "$GMX" ] || [ ! -x "$GMX" ]; then
    apt-get update -qq >/dev/null; apt-get install -y -qq gromacs >/dev/null
    GMX=$(command -v gmx)
fi
[ -n "$GMX" ] && [ -x "$GMX" ] || die "gromacs 不可用"
"$GMX" --version 2>/dev/null | grep -a "GROMACS version" | head -1

# H3 残基序号（1-based，VHH 序列内；与 phase3_scoring.py 同 motif）
read -r H3S H3E < <(python3 - <<'PY'
import re
seq = "".join(l.strip() for l in open("/mnt/workspace/AbAg_1OP9/input/vhh.fasta") if not l.startswith(">"))
m = re.search(r"C([^C]{5,25})WG[GAQ]", seq[-40:])
s = len(seq) - 40 + m.start(1); e = len(seq) - 40 + m.end(1) - 1
print(s + 1, e + 1)
PY
) || die "H3 motif 解析失败"
echo "H3 residues(1-based in VHH sequence): $H3S..$H3E"

gen_index(){ # $1=gro $2=ndx $3=H3S $4=H3E —— 组序: 0 Protein 1 Backbone 2 VHH 3 AG 4 VHH_CA 5 AG_CA 6 H3_CA
python3 - "$1" "$2" "$3" "$4" <<'PY'
import sys
gro, ndx, h3s, h3e = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
lines = open(gro).read().splitlines()
n = int(lines[1].split()[0])
atoms = lines[2:2+n]
SOLVENT = {"SOL", "WAT", "HOH", "NA", "CL", "K", "MG", "ZN", "CAL"}
def parse(i):
    l = atoms[i]
    return l[0:5].strip(), l[5:10].strip(), l[10:15].strip()  # resnum,resname,atom
# 链边界：首个含 OC1/OC2 的残基 = VHH C 端；溶剂首个残基 = 蛋白结束
vhh_end = None
for i in range(n):
    if parse(i)[2] in ("OC1", "OC2"):
        key = parse(i)[0] + parse(i)[1]
        vhh_end = i
        while vhh_end + 1 < n and parse(vhh_end + 1)[0] + parse(vhh_end + 1)[1] == key:
            vhh_end += 1
        break
prot_end = n
for i in range(n):
    if parse(i)[1] in SOLVENT:
        prot_end = i; break
assert vhh_end is not None and vhh_end < prot_end, (vhh_end, prot_end)
# VHH 残基块（连续同 resnum+resname 视为一残基）
def blocks(lo, hi):
    out = []  # (res_seq_idx1based, [atom_idx])
    for i in range(lo, hi):
        key = parse(i)[0] + parse(i)[1]
        if out and out[-1][2] == key:
            out[-1][1].append(i)
        else:
            out.append([len(out) + 1, [i], key])
    return out
vb = blocks(0, vhh_end + 1)
ab = blocks(vhh_end + 1, prot_end)
vhh_res = [i + 1 for i in range(n) if i <= vhh_end]
ag_res = [i + 1 for i in range(vhh_end + 1, prot_end)]
prot = [i + 1 for i in range(prot_end)]
bb = [i + 1 for i in range(prot_end) if parse(i)[2] in ("N", "CA", "C", "O")]
def ca_of_block(b):
    for i in b[1]:
        if parse(i)[2] == "CA":
            return i
    return None
vhh_ca_atoms = [c + 1 for b in vb if (c := ca_of_block(b)) is not None]
ag_ca_atoms = [c + 1 for b in ab if (c := ca_of_block(b)) is not None]
h3_atoms = [c + 1 for b in vb if h3s <= b[0] <= h3e and (c := ca_of_block(b)) is not None]
assert 10 < len(vb) < 200 and 10 < len(ab) < 200, (len(vb), len(ab))
assert len(h3_atoms) == h3e - h3s + 1, (len(h3_atoms), h3s, h3e)
def wr(name, lst):
    with open(ndx, "a") as f:
        f.write("[ %s ]\n" % name)
        for k in range(0, len(lst), 15):
            f.write(" ".join(str(x) for x in lst[k:k+15]) + "\n")
import os
os.remove(ndx) if os.path.exists(ndx) else None
wr("Protein", prot); wr("Backbone", bb); wr("VHH", vhh_res); wr("AG", ag_res)
wr("VHH_CA", vhh_ca_atoms); wr("AG_CA", ag_ca_atoms); wr("H3_CA", h3_atoms)
sys.stderr.write("index OK: VHH %d res / AG %d res / H3_CA %d atoms\n" % (len(vb), len(ab), len(h3_atoms)))
PY
}

for D in "$ROOT"/gromacs/candidate_*/; do
    CAND=$(basename "$D"); A="$D/analysis"; mkdir -p "$A"
    [ -f "$A/summary.json" ] && { echo "-- skip $CAND（已完成）"; continue; }
    [ -f "$D/md_10ns.xtc" ] && [ -f "$D/md_10ns.tpr" ] || { echo "-- 无 xtc/tpr：$CAND 跳过"; continue; }
    say "$CAND 轨迹分析"
    cd "$D"

    gen_index md_10ns.gro "$A/analysis.ndx" "$H3S" "$H3E" || die "$CAND index 生成"

    # 能量项菜单号解析
    printf '0\n' | "$GMX" energy -f md_10ns.edr -o /dev/null > "$A/emenu.log" 2>&1 || true
    ESEL=$(python3 - "$A/emenu.log" <<'PY'
import re, sys
txt = open(sys.argv[1]).read()
want = ["Temperature", "Pressure", "Potential", "Total-Energy"]
pairs = re.findall(r"(\d+)\s+([A-Za-z][\w.=-]*)", txt)
found = {}
for num, name in pairs:
    if name in want and name not in found:
        found[name] = num
sel = [found.get(w, "") for w in want if w in found]
print(" ".join(x for x in sel if x))
PY
)
    [ -n "$ESEL" ] || die "$CAND energy 菜单解析为空"
    printf '%s\n0\n' $ESEL | "$GMX" energy -f md_10ns.edr -o "$A/energy.xvg" > "$A/energy.log" 2>&1 || die "$CAND energy"
    echo "energy terms: $ESEL"

    printf "1 1\n"   | "$GMX" rms    -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -o "$A/rmsd_backbone.xvg"  > "$A/rms.log" 2>&1 || die "$CAND rms backbone"
    printf "5 4\n"   | "$GMX" rms    -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -o "$A/rmsd_vhh_agfit.xvg" >> "$A/rms.log" 2>&1 || die "$CAND rms vhh-agfit"
    printf "4 6\n"   | "$GMX" rms    -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -o "$A/rmsd_h3.xvg"        >> "$A/rms.log" 2>&1 || die "$CAND rms h3"
    printf "2\n"     | "$GMX" rmsf   -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -res -o "$A/rmsf_vhh.xvg"  > "$A/rmsf.log" 2>&1 || die "$CAND rmsf vhh"
    printf "3\n"     | "$GMX" rmsf   -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -res -o "$A/rmsf_ag.xvg"   >> "$A/rmsf.log" 2>&1 || die "$CAND rmsf ag"
    printf "0\n"     | "$GMX" gyrate -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -o "$A/gyrate.xvg"        > "$A/gyrate.log" 2>&1 || die "$CAND gyrate"
    printf "group VHH\ngroup AG\n" | "$GMX" hbond  -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -num "$A/hbond_num.xvg" > "$A/hbond.log" 2>&1 || die "$CAND hbond"
    printf "2 3\n"   | "$GMX" mindist -s md_10ns.tpr -f md_10ns.xtc -n "$A/analysis.ndx" -od "$A/mindist_inter.xvg" > "$A/mindist.log" 2>&1 || die "$CAND mindist"

    python3 - "$A" "$CAND" "$ESEL" <<'PY'
import json, sys, statistics as st
from pathlib import Path
A, CAND, esel = Path(sys.argv[1]), sys.argv[2], sys.argv[3].split()
def col(p, i=1):
    return [float(l.split()[i]) for l in open(p) if not l.startswith(("#", "@"))]
def stat(v):
    return {"mean": round(st.mean(v), 4), "last": round(v[-1], 4),
            "min": round(min(v), 4), "max": round(max(v), 4)} if v else {}
out = {"candidate": CAND,
       "rmsd_backbone_nm": stat(col(A/"rmsd_backbone.xvg")),
       "rmsd_vhh_agfit_nm": stat(col(A/"rmsd_vhh_agfit.xvg")),
       "rmsd_h3_nm": stat(col(A/"rmsd_h3.xvg")),
       "gyrate_nm": stat(col(A/"gyrate.xvg")),
       "hbond_inter_mean": round(st.mean(col(A/"hbond_num.xvg")), 2),
       "mindist_inter_min_nm": round(min(col(A/"mindist_inter.xvg")), 4)}
e = [l.split() for l in open(A/"energy.xvg") if not l.startswith(("#", "@"))]
for k, idx in zip(esel, range(1, len(esel)+1)):
    key = {"Temperature": "T_K", "Pressure": "P_bar",
           "Potential": "Pot_kJ", "Total-Energy": "Tot_kJ"}.get(k, k)
    out[key] = stat([float(r[idx]) for r in e if len(r) > idx])
json.dump(out, open(A/"summary.json", "w"), indent=1)
print("summary:", json.dumps(out)[:600])
PY
    [ -f "$A/summary.json" ] || die "$CAND summary 生成失败"
    cd "$ROOT"
done

say "合并 CSV + 收集 xvg"
mkdir -p "$ROOT/results/phase5"
python3 - <<'PY'
import csv, json, glob
ROOT = "/mnt/workspace/AbAg_1OP9"
rows = []
for f in sorted(glob.glob(f"{ROOT}/gromacs/candidate_*/analysis/summary.json")):
    s = json.load(open(f))
    cand = s.pop("candidate")
    flat = {"candidate": cand}
    for k, v in s.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                flat[f"{k}_{kk}"] = vv
        else:
            flat[k] = v
    rows.append(flat)
cols = []
for r in rows:
    for k in r:
        if k not in cols: cols.append(k)
with open(f"{ROOT}/results/phase5/md_analysis.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print(f"{len(rows)} candidates -> results/phase5/md_analysis.csv")
PY
for D in "$ROOT"/gromacs/candidate_*/; do
    C=$(basename "$D"); [ -d "$D/analysis" ] || continue
    mkdir -p "$ROOT/results/phase5/$C"
    cp "$D"/analysis/*.xvg "$D"/analysis/summary.json "$ROOT/results/phase5/$C/" 2>/dev/null || true
done
say "PHASE5a 完成 ✅ —— results/phase5/md_analysis.csv"
