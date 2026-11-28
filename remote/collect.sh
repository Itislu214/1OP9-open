#!/usr/bin/env bash
# =============================================================================
# collect — 在任意 ModelScope 实例上运行：打包小体积状态/日志/关键输出
# 供下载回本地（D:\01-Research\1OP9\downloads\）后由 Claude 检查。
# 只打包文本与小文件，不含 venv/权重/轨迹。用法：bash remote/collect.sh
# =============================================================================
set -eo pipefail
ROOT=/mnt/workspace/AbAg_1OP9
[ -d "$ROOT" ] || { echo "no $ROOT"; exit 1; }
cd "$ROOT"

STAMP=$(date +%Y%m%d_%H%M%S)
STAGE="$ROOT/status_${STAMP}"
mkdir -p "$STAGE"

{
  echo "== date: $(date)  host: $(hostname)"
  echo "== disk:";  df -h /mnt/workspace
  echo "== tree(predictions):"
  find predictions -maxdepth 3 -type f -printf '%10s  %p\n' 2>/dev/null | sort -k2
  echo "== tree(msa):"
  find msa -maxdepth 3 -type f -printf '%10s  %p\n' 2>/dev/null | sort -k2
} > "$STAGE/tree.txt" 2>&1 || true

cp -r input results "$STAGE/" 2>/dev/null || true
# 日志：每个文件截取头 20 + 尾 200 行，防超大文件
mkdir -p "$STAGE/logs"
for f in logs/*.log; do
    [ -f "$f" ] || continue
    { head -n 20 "$f"; echo "...(truncated)..."; tail -n 200 "$f"; } > "$STAGE/logs/$(basename "$f")"
done
# pilot 与各 seed 的结构文件（cif/pdb，通常 <2MB）
find predictions -type f \( -name '*.cif' -o -name '*.pdb' \) -size -5M \
    -exec cp --parents {} "$STAGE/" \; 2>/dev/null || true

tar -czf "$ROOT/status_${STAMP}.tar.gz" -C "$ROOT" "$(basename "$STAGE")"
rm -rf "$STAGE"
echo "OK: $ROOT/status_${STAMP}.tar.gz ($(du -h "$ROOT/status_${STAMP}.tar.gz" | cut -f1))"
echo "在 JupyterLab 左侧文件浏览器右键该文件 → Download，放到本地 D:\\01-Research\\1OP9\\downloads\\"
