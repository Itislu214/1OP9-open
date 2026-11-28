#!/usr/bin/env bash
# =============================================================================
# Phase 3b — CPU 实例：Top3 候选 GROMACS MD 预处理（workflow §12.2–12.6）
# pdb2gmx(amber99sb-ildn/TIP3P) → 盒子 → 溶剂 → 0.15M 离子 → 能量最小化
# 产出可直接进 GPU 阶段 NVT 的 em.gro/topol.top。
# 用法：bash remote/phase3_mdprep.sh   （读 results/top3.txt）
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
say(){ echo; echo "########## [PHASE3B] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE3B-FAIL] $*"; exit 1; }

command -v gmx >/dev/null || die "gmx 不存在（先 apt-get install -y gromacs）"
cd "$ROOT"

# ---- mdp 文件（workflow §12.5/12.6 + NVT/NPT/MD，GPU 阶段直接用）----
mkdir -p mdp
cat > mdp/ions.mdp <<'EOF'
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 500
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
EOF
cat > mdp/em.mdp <<'EOF'
integrator    = steep
emtol         = 1000.0
emstep        = 0.01
nsteps        = 50000
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 1.0
rvdw          = 1.0
pbc           = xyz
EOF
cat > mdp/nvt.mdp <<'EOF'
define          = -DPOSRES
integrator      = md
dt              = 0.002
nsteps          = 50000
nstxout-compressed = 5000
nstenergy       = 1000
nstlog          = 1000
continuation    = no
constraint_algorithm = lincs
constraints     = h-bonds
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
tcoupl          = V-rescale
tc-grps         = System
tau-t           = 0.1
ref-t           = 300
pcoupl          = no
pbc             = xyz
EOF
cat > mdp/npt.mdp <<'EOF'
define          = -DPOSRES
integrator      = md
dt              = 0.002
nsteps          = 50000
nstxout-compressed = 5000
nstenergy       = 1000
nstlog          = 1000
continuation    = yes
constraint_algorithm = lincs
constraints     = h-bonds
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
tcoupl          = V-rescale
tc-grps         = System
tau-t           = 0.1
ref-t           = 300
pcoupl          = Parrinello-Rahman
pcoupltype      = isotropic
tau-p           = 2.0
ref-p           = 1.0
compressibility = 4.5e-5
pbc             = xyz
EOF
sed 's/define          = -DPOSRES//' mdp/npt.mdp | sed 's/nsteps          = 50000/nsteps          = 5000000/' > mdp/md.mdp
say "mdp 文件就绪"

i=0
for cand in $(cat "$ROOT/results/top3.txt"); do
    i=$((i+1))
    CAND=$(printf "candidate_%02d_%s" "$i" "$cand")
    D="$ROOT/gromacs/$CAND"
    mkdir -p "$D"
    say "$CAND ：拓扑/溶剂/EM"
    [ -f "$D/em.gro" ] && { echo "已有 em.gro，跳过"; continue; }
    cp "$ROOT/scoring/$cand.pdb" "$D/complex.pdb"
    cd "$D"
    gmx pdb2gmx -f complex.pdb -o processed.gro -p topol.top -ff amber99sb-ildn -water tip3p -ignh \
        > pdb2gmx.log 2>&1 || die "$CAND pdb2gmx 失败（看 $D/pdb2gmx.log）"
    gmx editconf -f processed.gro -o boxed.gro -c -d 1.0 -bt dodecahedron > editconf.log 2>&1
    gmx solvate -cp boxed.gro -cs spc216.gro -o solvated.gro -p topol.top > solvate.log 2>&1
    gmx grompp -f "$ROOT/mdp/ions.mdp" -c solvated.gro -p topol.top -o ions.tpr -maxwarn 2 > grompp_ions.log 2>&1
    echo SOL | gmx genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15 > genion.log 2>&1 \
        || die "$CAND genion 失败"
    gmx grompp -f "$ROOT/mdp/em.mdp" -c ions.gro -p topol.top -o em.tpr -maxwarn 2 > grompp_em.log 2>&1
    gmx mdrun -deffnm em -nt 16 > em.log 2>&1 || die "$CAND EM 失败（看 $D/em.log）"
    tail -n 4 em.log | grep -a -e "Steepest Descents" -e "Potential Energy" || true
    echo "$CAND EM done: $(grep -a 'Potential Energy' em.log | tail -1)"
    cd "$ROOT"
done
say "PHASE3B 完成 ✅ —— gromacs/candidate_*/em.gro 就绪，GPU 阶段直接 NVT"
