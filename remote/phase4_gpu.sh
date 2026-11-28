#!/usr/bin/env bash
# =============================================================================
# Phase 4 — GPU 实例：Top3 候选 NVT → NPT → 10ns 生产 MD（workflow §12.7–12.9）
# 前置：gromacs/candidate_*/em.gro（phase3 已产出）、GPU 版 gmx
# CUDA gromacs：micromamba + conda-forge（cuda 构建）。失败则报错退出（不降级 CPU 跑 30h）。
# 幂等：已完成的候选自动跳过（检测 md_10ns.gro）。
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
say(){ echo; echo "########## [PHASE4] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE4-FAIL] $*"; exit 1; }

nvidia-smi >/dev/null || die "GPU 不可用"
cd "$ROOT"

mrun(){ # mrun <deffnm> <extra-args...>：CUDA 偶发 #700 非法地址，重试 3 次
    local d=$1; shift
    for i in 1 2 3; do
        "$GMX" mdrun -deffnm "$d" "$@" > "$d.log" 2>&1 && return 0
        echo "[PHASE4] mdrun $d 第${i}次失败，$((i*30))s 后重试" >&2
        sleep $((i*30))
    done
    return 1
}

say "安装 CUDA GROMACS（micromamba，持久化到 $ROOT/mamba）"
if ! ls "$ROOT/mamba/envs/gmx/bin/gmx" >/dev/null 2>&1; then
    MAMBA="$ROOT/mamba/bin/micromamba"
    if [ ! -x "$MAMBA" ]; then
        mkdir -p "$ROOT/mamba/bin"
        # micromamba 静态二进制（tuna 的 github-release 镜像；官方 micro.mamba.pm 曾 404）
        curl -fSL https://mirrors.tuna.tsinghua.edu.cn/github-release/mamba-org/micromamba-releases/LatestRelease/micromamba-linux-64 \
            -o "$MAMBA" || curl -fSL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 \
            -o "$MAMBA" || die "micromamba 下载失败"
        chmod +x "$MAMBA"
    fi
    "$MAMBA" --version || die "micromamba 不可执行"
    export MAMBA_ROOT_PREFIX="$ROOT/mamba/root"
    "$MAMBA" create -y -p "$ROOT/mamba/envs/gmx" \
        -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge "gromacs=*=nompi_cuda*" \
        2>&1 | tail -5 || die "gromacs cuda 安装失败（检查 conda-forge gromacs 变体名）"
fi
GMX="$ROOT/mamba/envs/gmx/bin/gmx"
"$GMX" --version 2>/dev/null | grep -a -e "GROMACS version" -e CUDA || die "gmx 无 CUDA 支持"

for d in "$ROOT"/gromacs/candidate_*/; do
    name=$(basename "$d")
    say "$name ：NVT/NPT/10ns"
    cd "$d"
    if [ ! -f md_10ns.gro ]; then
        if [ ! -f npt.gro ]; then
            [ -f nvt.gro ] || {
                "$GMX" grompp -f "$ROOT/mdp/nvt.mdp" -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 1 > grompp_nvt.log 2>&1 || die "$name grompp nvt"
                mrun nvt -nb gpu -nt 8 || die "$name nvt 运行"
            }
            tail -n 3 nvt.log | grep -a Temperature || true
            "$GMX" grompp -f "$ROOT/mdp/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 1 > grompp_npt.log 2>&1 || die "$name grompp npt"
            mrun npt -nb gpu -nt 8 || die "$name npt 运行"
        fi
        "$GMX" grompp -f "$ROOT/mdp/md.mdp" -c npt.gro -t npt.cpt -p topol.top -o md_10ns.tpr -maxwarn 1 > grompp_md.log 2>&1 || die "$name grompp md"
        CPT=""; [ -f md_10ns.cpt ] && CPT="-cpi md_10ns.cpt -append"
        mrun md_10ns $CPT -nb gpu -nt 8 || die "$name md_10ns 运行"
    fi
    echo "$name 完成: $(ls -la md_10ns.gro 2>/dev/null | awk '{print $5}') bytes"
    cd "$ROOT"
done
say "PHASE4 完成 ✅ —— 轨迹/日志在 gromacs/candidate_*/md_10ns.xtc"
