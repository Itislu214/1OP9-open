#!/usr/bin/env bash
# =============================================================================
# Phase 5 — CPU 实例编排（workflow §12.10 + §13）：
#   环境(gmx+venv 依赖含 DockQ) → 轨迹分析 → native validation(解封 1OP9)
# 幂等：analysis 按 summary.json、native 按 native_validation.csv 存在跳过。
# 用法：bash /mnt/workspace/remote/phase5_cpu.sh
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
PIP_ARGS=(-i https://pypi.tuna.tsinghua.edu.cn/simple)
say(){ echo; echo "########## [PHASE5] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE5-FAIL] $*"; exit 1; }
cd /mnt/workspace

say "Python venv_cpu（复用或新建）"
if [ ! -d "$ROOT/venv_cpu" ]; then
    python3 -m venv "$ROOT/venv_cpu"
    "$ROOT/venv_cpu/bin/pip" install -q --upgrade pip "${PIP_ARGS[@]}"
fi
PY=$ROOT/venv_cpu/bin/python
"$PY" -m pip install -q biopython freesasa pandas DockQ "${PIP_ARGS[@]}" || die "pip 依赖失败"
"$PY" -c "import Bio, freesasa, DockQ; print('biopython/freesasa/DockQ OK')"

say "轨迹分析（§12.10）"
[ -f "$ROOT/results/phase5/md_analysis.csv" ] && echo "已有 md_analysis.csv，跳过" \
    || bash /mnt/workspace/remote/phase5_analysis.sh || die "轨迹分析失败"

say "Native validation（§13，解封 reference_private/1OP9.cif）"
[ -f "$ROOT/results/phase5/native_validation.csv" ] && echo "已有 native_validation.csv，跳过" \
    || "$PY" /mnt/workspace/remote/phase5_native.py || die "native validation 失败"

say "PHASE5 全部完成 ✅ —— 回传：bash /mnt/workspace/remote/collect.sh"
