#!/usr/bin/env bash
# =============================================================================
# Phase 3 — CPU 实例编排：装免授权工具链 → 评分(phase3_scoring.py) → Top3 MD 预处理
# 用法：bash remote/phase3_cpu.sh
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
PIP_ARGS=(-i https://pypi.tuna.tsinghua.edu.cn/simple)
say(){ echo; echo "########## [PHASE3] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE3-FAIL] $*"; exit 1; }

say "系统依赖：gromacs + hmmer"
command -v gmx >/dev/null || { apt-get update -qq >/dev/null; apt-get install -y -qq gromacs hmmer >/dev/null; }
command -v gmx >/dev/null || die "gromacs 安装失败"
command -v hmmscan >/dev/null || die "hmmer 安装失败"
gmx --version 2>/dev/null | grep -a -e version -e GROMACS | head -3

say "Python 环境 venv_cpu"
[ -d "$ROOT/venv_cpu" ] || python3 -m venv "$ROOT/venv_cpu"
# shellcheck disable=SC1091
source "$ROOT/venv_cpu/bin/activate"
python -m pip install -q --upgrade pip "${PIP_ARGS[@]}"
python -m pip install -q biopython freesasa prodigy-prot pandas scikit-learn "${PIP_ARGS[@]}" || die "pip 依赖失败"
python -c "import Bio, freesasa; print('biopython/freesasa OK')"

say "ANARCI（失败则脚本内正则回退）"
python -c "import anarci" 2>/dev/null || python -m pip install -q "git+https://github.com/oxpig/ANARCI.git" "${PIP_ARGS[@]}" 2>&1 | tail -2 || true
python -c "import anarci; print('ANARCI OK')" || echo "ANARCI 不可用 → 用 motif 回退"

say "评分（PRODIGY + H3 pLDDT + 合并初筛）"
python /mnt/workspace/remote/phase3_scoring.py || die "评分失败"

say "Top3 MD 预处理"
bash /mnt/workspace/remote/phase3_mdprep.sh || die "MD 预处理失败"

say "PHASE3 全部完成 ✅"
