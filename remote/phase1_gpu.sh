#!/usr/bin/env bash
# =============================================================================
# Phase 1 — 在 ModelScope「NVIDIA GPU Notebook」上运行（workflow.md §2–§8.1）
# 内容：目录 → 环境/停止条件检查 → venv + Protenix 安装 → 1OP9 序列提取
#       → 输入 JSON → MSA（无模板）→ seed 101 pilot 推理 → 结构可读性验证
# 特性：幂等，中断后重启实例重跑本脚本即自动续跑；任何失败立即停止。
# 用法：bash remote/phase1_gpu.sh
# =============================================================================
set -eo pipefail

export ROOT=/mnt/workspace/AbAg_1OP9
PIP_ARGS=(-i https://mirrors.aliyun.com/pypi/simple/)

say(){ echo; echo "########## [PHASE1] $* ##########"; }
die(){ echo "!!!!!!!!! [PHASE1-FAIL] $* —— 修复后重跑本脚本即可从断点续跑"; exit 1; }

mkdir -p "$ROOT"/{input,msa,predictions,structures,rosetta,scoring,gromacs,validation,results,logs,scripts,reference_private,hf_cache}
mkdir -p "$ROOT"/{predictions/raw,predictions/selected,predictions/pilot,structures/pdb}
exec > >(tee -a "$ROOT/logs/phase1.log") 2>&1

say "§2 项目目录就绪：$ROOT"

# ------------------------------------------------------------- §3 环境检查
say "§3 硬件与环境检查（停止条件）"
nvidia-smi | tee "$ROOT/results/gpu_info.txt" || die "nvidia-smi 失败：GPU 未就绪，不要继续"
free -h
df -h /mnt/workspace
nproc
PY=$(command -v python3 || command -v python)
[ -n "$PY" ] || die "找不到 python"
"$PY" --version
"$PY" - <<'PYCHK' || die "Python 版本需 3.10–3.12：换 Notebook 镜像（PyTorch 2.x / Python≥3.10）后重跑"
import sys
assert (3, 10) <= sys.version_info[:2] <= (3, 12), sys.version
PYCHK
AVAIL_GB=$(df -BG --output=avail /mnt/workspace | tail -1 | tr -dc '0-9')
[ "$AVAIL_GB" -ge 30 ] || die "/mnt/workspace 仅剩 ${AVAIL_GB}G（需 ≥30G）"

# --------------------------------------------------- §4 venv + Protenix 安装
say "§4 安装 Protenix v1（独立 venv，不动系统 CUDA/PyTorch）"
[ -d "$ROOT/venv" ] || "$PY" -m venv "$ROOT/venv"
# shellcheck disable=SC1091
source "$ROOT/venv/bin/activate"
python -m pip install --upgrade pip setuptools wheel "${PIP_ARGS[@]}"
python -m pip install protenix biopython freesasa "${PIP_ARGS[@]}"
protenix --help > /dev/null || die "protenix CLI 不可用"

# 权重与缓存写入持久盘，避免实例重启后重复下载
export HF_HOME="$ROOT/hf_cache"
export MODELSCOPE_CACHE="$ROOT/hf_cache/modelscope"

python - <<'PYCHK' || die "PyTorch 无法识别 CUDA：停止（workflow §3 停止条件）"
import torch, protenix
print("torch:", torch.__version__)
print("cuda available:", torch.cuda.is_available())
assert torch.cuda.is_available()
print("gpu:", torch.cuda.get_device_name(0))
print("vram_gb:", round(torch.cuda.get_device_properties(0).total_memory / 1024**3, 2))
print("protenix:", protenix.__file__)
PYCHK

# 版本记录（workflow §4）
pip freeze            > "$ROOT/results/pip_freeze.txt"
python --version      > "$ROOT/results/python_version.txt"
protenix pred --help  > "$ROOT/results/protenix_pred_help.txt" 2>&1 || true
say "§4 完成：环境与版本已记录到 $ROOT/results"

# ------------------------------------------------------------- §5 1OP9 序列
say "§5 下载 1OP9 CIF 并提取序列（仅序列，坐标不进预测流程）"
cd "$ROOT/reference_private"
wget -nc https://files.rcsb.org/download/1OP9.cif \
  || die "1OP9.cif 下载失败：手动下载后上传到 $ROOT/reference_private/ 再重跑"

cat > "$ROOT/scripts/extract_sequences.py" <<'PY'
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path

cif_path = Path("/mnt/workspace/AbAg_1OP9/reference_private/1OP9.cif")
out = Path("/mnt/workspace/AbAg_1OP9/input")

d = MMCIF2Dict(str(cif_path))

def as_list(x):
    return x if isinstance(x, list) else [x]

asym = as_list(d["_struct_asym.id"])
entity = as_list(d["_struct_asym.entity_id"])
poly_entity = as_list(d["_entity_poly.entity_id"])
poly_seq = as_list(d["_entity_poly.pdbx_seq_one_letter_code_can"])

seq_by_entity = dict(zip(poly_entity, poly_seq))
chain_to_entity = dict(zip(asym, entity))

for chain in ("A", "B"):
    if chain not in chain_to_entity:
        raise RuntimeError(f"Missing chain {chain}")

    seq = seq_by_entity[chain_to_entity[chain]]
    seq = "".join(seq.split()).replace("U", "X")
    if not seq or any(x not in "ACDEFGHIKLMNPQRSTVWYX" for x in seq):
        raise RuntimeError(f"Invalid sequence for chain {chain}")

    role = "vhh" if chain == "A" else "antigen"
    with open(out / f"{role}.fasta", "w") as f:
        f.write(f">{role}_1OP9_chain_{chain}\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i + 60] + "\n")

    print(chain, role, len(seq), seq)
PY
python "$ROOT/scripts/extract_sequences.py"
python - <<'PYCHK' || die "序列长度校验失败（预期 VHH=121 / Antigen=130，workflow §5）"
def rd(p):
    return "".join(x for x in open(p).read().splitlines() if not x.startswith(">"))
v = rd("/mnt/workspace/AbAg_1OP9/input/vhh.fasta")
a = rd("/mnt/workspace/AbAg_1OP9/input/antigen.fasta")
assert len(v) == 121 and len(a) == 130, (len(v), len(a))
print("seq OK: VHH", len(v), "Antigen", len(a))
PYCHK

# --------------------------------------------------------- §6 输入 JSON
say "§6 构造 Protenix 输入 JSON（链 ID：H=VHH, A=抗原）"
cat > "$ROOT/scripts/make_input.py" <<'PY'
import json
from pathlib import Path

root = Path("/mnt/workspace/AbAg_1OP9")

def read_fasta(path):
    lines = path.read_text().splitlines()
    return "".join(x.strip() for x in lines if not x.startswith(">"))

vhh = read_fasta(root / "input/vhh.fasta")
ag = read_fasta(root / "input/antigen.fasta")

job = [{
    "name": "1OP9_VHH_Lysozyme",
    "sequences": [
        {"proteinChain": {"sequence": vhh, "count": 1, "id": ["H"]}},
        {"proteinChain": {"sequence": ag, "count": 1, "id": ["A"]}}
    ]
}]

out = root / "input/1OP9_protenix.json"
out.write_text(json.dumps(job, indent=2))
print(out)
print("VHH:", len(vhh), "Antigen:", len(ag))
PY
python "$ROOT/scripts/make_input.py"
python -m json.tool "$ROOT/input/1OP9_protenix.json" > /dev/null || die "输入 JSON 解析失败"

# ------------------------------------------------------------- §7 MSA
say "§7 MSA 生成（只 MSA，不跑 mt/prep 模板搜索）"
MSA_PATH_FILE="$ROOT/input/msa_json.path"
if [ -s "$MSA_PATH_FILE" ] && [ -f "$(cat "$MSA_PATH_FILE")" ]; then
    echo "已有 MSA JSON，跳过生成"
else
    protenix msa \
      -i "$ROOT/input/1OP9_protenix.json" \
      -o "$ROOT/msa" \
      --msa_server_mode protenix \
      2>&1 | tee "$ROOT/logs/msa.log" || die "protenix msa 失败（查看 $ROOT/logs/msa.log）"
fi
MSA_JSON=""
[ -f "$ROOT/input/1OP9_protenix-update-msa.json" ] && MSA_JSON="$ROOT/input/1OP9_protenix-update-msa.json"
[ -z "$MSA_JSON" ] && MSA_JSON=$(find "$ROOT/msa" "$ROOT/input" -maxdepth 2 -name '*update*msa*.json' -o -name '*.json' -path "*msa*" -type f 2>/dev/null | head -1)
[ -n "$MSA_JSON" ] || die "未找到 MSA 处理后的 JSON（input/ 与 msa/ 都没有）"
echo "$MSA_JSON" > "$MSA_PATH_FILE"
echo "MSA_JSON=$MSA_JSON"
python -m json.tool "$MSA_JSON" > /dev/null || die "MSA JSON 解析失败"
MSA_JSON="$MSA_JSON" python - <<'PYCHK' || die "unpairedMsaPath 校验失败（workflow §7）"
import json, os
p = os.environ["MSA_JSON"]
for job in json.load(open(p)):
    for item in job["sequences"]:
        c = item["proteinChain"]
        path = c.get("unpairedMsaPath")
        print("len", len(c["sequence"]), "msa", path)
        if not path or not os.path.isfile(path):
            raise SystemExit(1)
print("MSA paths OK")
PYCHK

# ---------------------------------------------------- §8.1 pilot 推理 seed=101
say "§8.1 pilot：protenix_base_20250630_v1.0.0, seed 101 × 1 sample"
if find "$ROOT/predictions/pilot" -type f \( -name '*.cif' -o -name '*.pdb' \) | grep -q .; then
    echo "pilot 已有结构文件，跳过推理"
else
    protenix pred \
      -i "$MSA_JSON" \
      -o "$ROOT/predictions/pilot" \
      -s 101 -e 1 \
      -n protenix_base_20250630_v1.0.0 \
      --use_msa true \
      --use_template false \
      --use_default_params true \
      --enable_cache true \
      2>&1 | tee "$ROOT/logs/prediction_pilot.log" || die "pilot 推理失败（OOM/NaN/权重错误均看 prediction_pilot.log）"
fi
echo "--- pilot 输出文件 ---"
find "$ROOT/predictions/pilot" -type f -printf '%10s  %p\n'

# ------------------------------------------------- pilot 结果可读性验证
say "验证 pilot 结构（Biopython 可读、双链、长度正确）"
python - <<'PYCHK' || die "pilot 结构验证未通过（workflow §8.1 通过标准）"
from pathlib import Path
from Bio.PDB import MMCIFParser, PDBParser

root = Path("/mnt/workspace/AbAg_1OP9/predictions/pilot")
cands = sorted([*root.rglob("*.cif"), *root.rglob("*.pdb")],
               key=lambda p: (p.suffix != ".cif", str(p)))
assert cands, "pilot 目录无结构文件"
p = cands[0]
print("structure:", p)
parser = MMCIFParser(QUIET=True) if p.suffix == ".cif" else PDBParser(QUIET=True)
s = parser.get_structure("x", str(p))
for c in s[0]:
    res = list(c.get_residues())
    atoms = [a for r in res for a in r.get_atoms()]
    bs = [a.bfactor for a in atoms]
    print(f"chain {c.id}: {len(res)} residues, {len(atoms)} atoms, meanB={sum(bs)/len(bs):.1f}")
chains = sorted(c.id for c in s[0])
assert len(chains) == 2, f"链数量异常: {chains}"
print("chains:", chains)
print("pilot PASS")
PYCHK

say "PHASE1 全部通过 ✅"
echo "下一步（在 GPU 实例上）：bash remote/phase2_gpu.sh   # 5 seeds × 1 sample"
echo "之后（任意实例）：      bash remote/collect.sh       # 生成 status.tar.gz 回传"
