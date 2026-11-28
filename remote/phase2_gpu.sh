#!/usr/bin/env bash
# =============================================================================
# Phase 2 — 在 ModelScope「NVIDIA GPU Notebook」上运行（workflow.md §8.2）
# 内容：seeds 101–105 × 1 sample，各自独立目录，失败即停，已完成 seed 自动跳过
# 前置：phase1_gpu.sh 已通过（$ROOT/input/msa_json.path 存在）
# 用法：bash remote/phase2_gpu.sh
# =============================================================================
set -eo pipefail

export ROOT=/mnt/workspace/AbAg_1OP9
say(){ echo; echo "########## [PHASE2] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE2-FAIL] $*"; exit 1; }

mkdir -p "$ROOT/logs"
exec > >(tee -a "$ROOT/logs/phase2.log") 2>&1

nvidia-smi > /dev/null || die "GPU 未就绪"
[ -s "$ROOT/input/msa_json.path" ] || die "缺少 $ROOT/input/msa_json.path：先跑 phase1_gpu.sh"
MSA_JSON=$(cat "$ROOT/input/msa_json.path")
[ -f "$MSA_JSON" ] || die "MSA JSON 不存在：$MSA_JSON，重跑 phase1"

export HF_HOME="$ROOT/hf_cache"
export MODELSCOPE_CACHE="$ROOT/hf_cache/modelscope"
# shellcheck disable=SC1091
source "$ROOT/venv/bin/activate"

say "开始 5 seeds（model=protenix_base_20250630_v1.0.0, MSA=$MSA_JSON）"
for seed in 101 102 103 104 105; do
    OUT="$ROOT/predictions/seed_${seed}"
    if find "$OUT" -type f \( -name '*.cif' -o -name '*.pdb' \) 2>/dev/null | grep -q .; then
        echo "--- seed ${seed}: 已完成，跳过 ---"
        continue
    fi
    mkdir -p "$OUT"
    echo "--- seed ${seed}: 推理开始 $(date) ---"
    protenix pred \
      -i "$MSA_JSON" \
      -o "$OUT" \
      -s "$seed" -e 1 \
      -n protenix_base_20250630_v1.0.0 \
      --use_msa true \
      --use_template false \
      --use_default_params true \
      --enable_cache true \
      2>&1 | tee "$ROOT/logs/seed_${seed}.log" || die "seed ${seed} 失败（其余 seed 未跑，重跑本脚本续跑）"
    echo "--- seed ${seed}: 推理结束 $(date) ---"
done

say "全部输出结构"
find "$ROOT/predictions" -type f \( -name '*.cif' -o -name '*.pdb' \) -printf '%10s  %p\n'
n=0
for seed in 101 102 103 104 105; do
    find "$ROOT/predictions/seed_${seed}" -type f \( -name '*.cif' -o -name '*.pdb' \) 2>/dev/null | grep -q . && n=$((n+1))
done
[ "$n" -eq 5 ] || die "仅 ${n}/5 个 seed 有结构"
say "PHASE2 完成 ✅（5/5 seeds）——下一步在 CPU 实例做结构初筛/Rosetta；先跑 bash remote/collect.sh 回传状态"
