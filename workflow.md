**以 Protenix v1 为唯一预测模型、以 1OP9 为验证体系、适配 ModelScope Notebook 免费算力**的完整执行方案。

这次按“能运行、能复现、能检查、能恢复”来组织，不再把未经验证的命令当成确定接口。工作流分成两层：

- **主流程**：Protenix v1 预测 → 结构初筛 → Rosetta 局部修复 → 多工具评分 → GROMACS MD → 1OP9 原生结构验证。
- **执行控制**：环境诊断、版本锁定、输入检查、阶段性保存、失败退出、结果汇总。

预测阶段不使用 AF3、Protenix v2，也不使用 1OP9 的实验坐标或结构模板。实验结构在最终验证阶段才解封。

## **1. 固定实验设计与版本**

先把所有可能引起结果差异的选择固定下来。

| 项目          | 固定设置                               |
| ----------- | ---------------------------------- |
| 复合物         | PDB 1OP9                           |
| VHH         | 1OP9 Chain A，121 aa                |
| 抗原          | 1OP9 Chain B，human lysozyme，130 aa |
| 预测模型        | `protenix_base_20250630_v1.0.0`    |
| 模型版本        | Protenix v1                        |
| MSA         | 开启                                 |
| 结构模板        | 关闭                                 |
| Seeds       | 101–105                            |
| 每个 seed 样本数 | 1，初筛后再增加                           |
| Rosetta     | CDR-H3 优先局部修复                      |
| MD          | GROMACS，先 10 ns                    |
| 最终验证        | 1OP9 native structure              |

RCSB 确认 1OP9 是骆驼 VHH HL6 与人 Lysozyme C 的复合物，分辨率 1.86 Å，Chain A 是 VHH，Chain B 是抗原。

[image](https://www.google.com/s2/favicons?domain=https://www.rcsb.org\&sz=32)

RCSB PDB+1



### **为什么选择这个 checkpoint？**

官方同时提供：

- `protenix_base_default_v1.0.0`：训练数据截止 2021-09-30，适合时间截止一致的基准比较。
- `protenix_base_20250630_v1.0.0`：训练数据截止 2025-06-30，官方定位为实际应用模型。

本次以第二个作为主模型，因为目标是得到当前 v1 系列的实用预测结果；不要把两个 checkpoint 的预测混成一个模型的结果。官方仓库仍将 `protenix_base_default_v1.0.0` 作为默认推荐模型，因此如果后续要发表严谨的模型比较，建议再单独跑一次 default checkpoint 作为对照。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+2



**数据泄漏说明：** 1OP9 于 2003 年公开，两个 checkpoint 的训练截止时间都晚于它。因此本实验不能被描述为独立盲测，只能称为无显式模板输入的流程验证。这个限制不能通过不下载 native 文件来消除。

## **2. 项目目录**

整个项目统一放在持久化目录：

```
export ROOT=/mnt/workspace/AbAg_1OP9

mkdir -p $ROOT/{input,msa,predictions,structures,rosetta,scoring,gromacs,validation,results,logs,scripts,reference_private}
mkdir -p $ROOT/{predictions/raw,predictions/selected,structures/pdb}
```

最终目录的分工：

| 目录                  | 内容                  |
| ------------------- | ------------------- |
| `input`             | FASTA、Protenix JSON |
| `msa`               | MSA 文件及处理后的 JSON    |
| `predictions`       | Protenix 原始预测结果     |
| `structures`        | 标准化 PDB、链拆分结果       |
| `rosetta`           | 修复前后结构              |
| `scoring`           | 多工具评分               |
| `gromacs`           | MD 输入、轨迹、分析         |
| `validation`        | native 比较           |
| `reference_private` | 1OP9 原始实验结构         |
| `results`           | 汇总表和最终结果            |
| `logs`              | 全部运行日志              |

重要原则：预测阶段只读取 `input`、`msa`，不能读取 `reference_private`。

## **3. 启动 ModelScope 并检查环境**

使用 NVIDIA GPU Notebook。先执行：

```
nvidia-smi
free -h
df -h /mnt/workspace
nproc
python --version
```

检查 GPU 是否可被 PyTorch 识别：

```
python - <<'PY'
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("GPU:", torch.cuda.get_device_name(0))
    print("VRAM GB:", round(torch.cuda.get_device_properties(0).total_memory/1024**3, 2))
PY
```



停止条件

&#x20;如果 CUDA 不可用、磁盘空间不足或 GPU Notebook 没有真正启动，不要继续安装和运行预测。



ModelScope 的重要文件应写入 `/mnt/workspace`。不要假设 Notebook 有公网 SSH、SLURM 或 `sbatch`。

## **4. 安装 Protenix v1**

官方安装入口为 PyPI，官方推理命令为 `protenix pred`。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+1



建议先在独立环境中安装，不要为了 Protenix 盲目升级系统已有的 CUDA 或 PyTorch：

```
python -m venv $ROOT/venv
source $ROOT/venv/bin/activate

python -m pip install --upgrade pip setuptools wheel
python -m pip install protenix --index-url https://pypi.org/simple

protenix --help
protenix pred --help
protenix msa --help
```

检查：

```
python - <<'PY'
import torch, protenix
print("torch:", torch.__version__)
print("cuda:", torch.cuda.is_available())
print("protenix:", protenix.__file__)
PY
```

安装成功不代表模型权重已经准备好。首次预测需要下载 checkpoint；因此应先确认模型下载完成、文件大小正常、磁盘空间足够。

**版本记录：**

```
pip freeze > $ROOT/results/pip_freeze.txt
python --version > $ROOT/results/python_version.txt
nvidia-smi > $ROOT/results/gpu_info.txt
protenix pred --help > $ROOT/results/protenix_pred_help.txt
```

这样后续即使升级软件，也可以知道原实验使用了什么环境。

## **5. 准备 1OP9 序列**

这里需要修正一个很容易导致错误的做法：**不要把整个 1OP9 CIF 转换成预测输入 JSON。** 那会把实验结构坐标带入预测流程。

本阶段只从 CIF 读取聚合物序列。

```
cd $ROOT/reference_private
wget -nc https://files.rcsb.org/download/1OP9.cif
```

安装 Biopython：

```
source $ROOT/venv/bin/activate
pip install biopython
```

创建序列提取脚本：

```
cat > $ROOT/scripts/extract_sequences.py <<'PY'
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path

cif_path = Path("/mnt/workspace/AbAg_1OP9/reference_private/1OP9.cif")
out = Path("/mnt/workspace/AbAg_1OP9/input")
out.mkdir(parents=True, exist_ok=True)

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
            f.write(seq[i:i+60] + "\n")

    print(chain, role, len(seq), seq)
PY

python $ROOT/scripts/extract_sequences.py
```

预期长度：

- VHH：121 aa
- Antigen：130 aa

如果不符合，不要继续预测；先检查 CIF 的链映射和序列提取逻辑。

## **6. 构造 Protenix 输入 JSON**

Protenix 的输入顶层是 JSON 数组，每个任务包含 `name` 和 `sequences`；每条蛋白链用 `proteinChain` 表示。`unpairedMsaPath`、`pairedMsaPath` 和 `templatesPath` 都是可选字段。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+1



先生成不含 MSA 路径的基础 JSON：

```
cat > $ROOT/scripts/make_input.py <<'PY'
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
        {"proteinChain": {
            "sequence": vhh,
            "count": 1,
            "id": ["H"]
        }},
        {"proteinChain": {
            "sequence": ag,
            "count": 1,
            "id": ["A"]
        }}
    ]
}]

out = root / "input/1OP9_protenix.json"
out.write_text(json.dumps(job, indent=2))
print(out)
print("VHH:", len(vhh), "Antigen:", len(ag))
PY

python $ROOT/scripts/make_input.py
python -m json.tool $ROOT/input/1OP9_protenix.json
```

预测中的链 ID 使用 H（VHH）和 A（抗原），避免与 native Chain A/B 混淆。最终验证时再统一链 ID。

## **7. MSA 生成：只跑 MSA，不跑模板搜索**

官方 `protenix msa` 可以接收 JSON 文件，并将生成的 MSA 路径更新到新的 JSON。`protenix mt` 和 `protenix prep` 会涉及模板搜索，因此本项目不使用它们。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+1



执行：

```
protenix msa \
  -i $ROOT/input/1OP9_protenix.json \
  -o $ROOT/msa \
  --msa_server_mode protenix \
  2>&1 | tee $ROOT/logs/msa.log
```

查看输出：

```
find $ROOT/msa -type f
```

找到 MSA 处理后生成的 JSON：

```
find $ROOT/msa -name '*.json' -type f
```

将实际输出路径保存下来，例如：

```
export MSA_JSON=/实际输出的/处理后.json
```

检查该 JSON：

```
python -m json.tool "$MSA_JSON"
```

确认两条链都具有有效的 `unpairedMsaPath`，且路径确实存在：

```
python - <<'PY'
import json, os

p = os.environ["MSA_JSON"]
data = json.load(open(p))

for job in data:
    for item in job["sequences"]:
        chain = item["proteinChain"]
        path = chain.get("unpairedMsaPath")
        print("length:", len(chain["sequence"]), "MSA:", path)
        if not path or not os.path.isfile(path):
            raise RuntimeError("Missing MSA file")
PY
```

这里使用各自链的 unpaired MSA，不构造抗体与抗原之间的配对共进化 MSA。

**模板泄漏控制：**

- 不运行 `protenix mt`。
- 不运行 `protenix prep`。
- 不提供 `templatesPath`。
- 预测时再显式设置 `--use_template false`。

这可以确保没有主动引入模板搜索结果。

## **8. Protenix v1 推理**

官方 CLI 的参数中，`-s` 是随机种子，`-e` 是每个 seed 生成的样本数，`-n` 指定模型。v1 默认参数对应 10 个 Pairformer cycles 和 200 个 diffusion steps。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+1



### **8.1 先跑一个 seed**

```
mkdir -p $ROOT/predictions/pilot

protenix pred \
  -i "$MSA_JSON" \
  -o $ROOT/predictions/pilot \
  -s 101 \
  -e 1 \
  -n protenix_base_20250630_v1.0.0 \
  --use_msa true \
  --use_template false \
  --use_default_params true \
  --enable_cache true \
  2>&1 | tee $ROOT/logs/prediction_pilot.log
```

检查：

```
nvidia-smi
find $ROOT/predictions/pilot -type f
tail -n 50 $ROOT/logs/prediction_pilot.log
```

通过标准：

1. 进程正常退出。
2. 预测结构文件生成。
3. 输出结构能够被 Biopython 读取。
4. 两条链均存在。
5. 没有 OOM、NaN 或缺失权重错误。

### **8.2 再跑 5 个 seeds**

Pilot 通过后运行：

```
for seed in 101 102 103 104 105
do
    OUT=$ROOT/predictions/seed_${seed}
    mkdir -p "$OUT"

    protenix pred \
      -i "$MSA_JSON" \
      -o "$OUT" \
      -s "$seed" \
      -e 1 \
      -n protenix_base_20250630_v1.0.0 \
      --use_msa true \
      --use_template false \
      --use_default_params true \
      --enable_cache true \
      2>&1 | tee "$ROOT/logs/seed_${seed}.log" || break
done
```

每次只生成一个样本，降低显存峰值，也方便失败后单独重跑。

**本轮总计：5 个独立 seeds × 1 个 sample = 最多 5 个候选结构。**

如果时间和显存允许，后续再考虑每个 seed 增加到 2–5 个 samples。不要一开始就设置 5 seeds × 5 samples：对于当前 36 小时 GPU 配额，先保证整条工作流跑通更重要。

## **9. 结构文件整理和质量初筛**

首先不要假设 Protenix 输出一定是 `.pdb`。先查看实际格式：

```
find $ROOT/predictions -type f \
  \( -name '*.cif' -o -name '*.mmcif' -o -name '*.pdb' \)
```

将每个 seed 的预测结构整理到：

```
structures/
├── seed_101/
├── seed_102/
├── seed_103/
├── seed_104/
└── seed_105/
```

Protenix 可能输出结构、置信度文件和中间数据；保留完整原始目录，不要只保存最终 PDB。

### **9.1 初筛指标**

| 指标                 | 评价内容         | 用途            |
| ------------------ | ------------ | ------------- |
| pLDDT              | 残基局部可信度      | 检查 H3 和抗原局部结构 |
| PAE                | 相对位置不确定性     | 检查链间相对定位      |
| ipTM               | 链间预测置信度      | 仅在输出中实际提供时使用  |
| Interface contacts | 两条链接触数量      | 检查界面是否形成      |
| BSA                | 界面埋藏面积       | 检查界面大小        |
| Clash score        | 原子碰撞         | 检查结构几何        |
| H3 confidence      | CDR-H3 局部可信度 | 重点筛查识别环       |

注意：不要把不存在的 ipTM、PAE 字段补成 0，也不要将 CIF 的 B-factor 未经确认就当成 pLDDT。先确认输出文件中的字段定义，再进行统计。

### **9.2 结构几何检查**

安装基础工具：

```
pip install freesasa
```

至少检查：

- 是否有断裂肽链。
- 是否有严重原子重叠。
- 是否有缺失残基或异常原子。
- 是否有非标准氨基酸。
- VHH 与抗原是否形成合理界面。
- CDR-H3 是否出现异常拉伸或穿插。

筛选原则：先排除结构错误的候选，再保留 Top 3–5。**这一阶段不使用 native RMSD、DockQ 或 native 接触图。**

## **10. Rosetta 局部修复**

这里区分两个任务：

- **Side-chain repacking**：改变侧链 rotamer，通常较容易执行。
- **CDR-H3 backbone remodeling**：改变 H3 主链构象，需要明确环区残基编号和 loop 建模策略，不能用普通全结构 FastRelax 代替。

### **10.1 安装和准备**

Rosetta 需要按其软件许可获取。安装后确认：

```
which relax.default.linuxgccrelease
which InterfaceAnalyzer.default.linuxgccrelease
```

不同发行包的可执行文件名可能不同，以实际安装文件为准。

定义环境变量：

```
export ROSETTA3=/实际的/rosetta/main
export ROSETTA_BIN=$ROSETTA3/source/bin
export ROSETTA_DB=$ROSETTA3/database
```

### **10.2 CDR-H3 编号**

先用 ANARCI 或同类抗体编号工具对 VHH 进行 IMGT 编号，记录：

- H3 起始残基。
- H3 结束残基。
- H3 两侧 anchor 残基。
- 预测结构中的实际 PDB residue number。

不能直接把 IMGT 编号当成 PDB residue number；两者必须建立映射。

### **10.3 第一轮：侧链重排与受约束局部松弛**

先对 Top 3–5 候选做侧链 repacking 和轻度受约束优化，保存修复前后结构。

Rosetta FastRelax 的官方命令示例：

[image](https://www.google.com/s2/favicons?domain=https://docs.rosettacommons.org\&sz=32)

Rosetta Commons+1



```
relax.default.linuxgccrelease \
  -database $ROSETTA_DB \
  -in:file:s candidate.pdb \
  -in:file:fullatom \
  -relax:quick \
  -relax:constrain_relax_to_start_coords \
  -relax:coord_cst_stdev 0.5 \
  -nstruct 3 \
  -out:path:all $ROOT/rosetta/fastrelax
```

这是**受约束的整体 FastRelax**，不是严格 H3-only backbone remodeling。它用于清理局部结构和缓解不合理侧链构象，不能声称只优化了 CDR-H3。

### **10.4 第二轮：真正的 H3 局部 backbone 修复**

需要根据 ANARCI 映射得到的 H3 residue range，构建 RosettaScripts `MoveMap` / `FastRelax` 或 loop remodeling protocol：

- H3 主链：允许移动。
- H3 侧链：允许 repacking。
- H3 两侧 anchor：限制移动或施加约束。
- VHH framework：固定或强约束。
- 抗原骨架：固定或强约束。
- 界面周围侧链：允许 repacking。

每个候选建议生成 3–5 个局部 decoys，按几何质量和局部能量筛选。不要允许整个抗原或 VHH framework 无约束移动。

**重要：** 这一步必须有真实的 IMGT residue mapping 和 MoveMap 文件才能执行。没有编号映射之前，不能给出一个对所有结构都正确的 H3-only 命令。

## **11. 多工具评分**

对修复前后候选分别评分，不要只对修复后结构评分。

### **11.1 Rosetta InterfaceAnalyzer**

```
InterfaceAnalyzer.default.linuxgccrelease \
  -database $ROSETTA_DB \
  -s candidate.pdb \
  -interface H_A \
  -pack_input true \
  -pack_separated true \
  -add_regular_scores_to_scorefile true \
  -out:file:score_only scoring.sc
```

这里 `H_A` 表示 VHH Chain H 与抗原 Chain A 的界面。若实际输出链名不同，必须先核对链名。

Rosetta InterfaceAnalyzer 能评估界面能量、界面面积和相关结构指标，但不是实验亲和力测定。

[image](https://www.google.com/s2/favicons?domain=https://docs.rosettacommons.org\&sz=32)

Rosetta Commons+1



### **11.2 PRODIGY**

```
pip install prodigy-prot
prodigy candidate.pdb
```

PRODIGY 基于界面分子间接触估计结合亲和力；它不是精确的实验 KD 预测，也不应被单独用来决定结构排名。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub+1



### **11.3 汇总评分表**

```
candidate_id
seed
sample
pLDDT
PAE
ipTM
H3_confidence
interface_contacts
BSA
clash_score
Rosetta_dG
Rosetta_dSASA
PRODIGY_deltaG
PRODIGY_Kd
```

缺失值留空，不填 0。

### **11.4 选择 Top 2–3**

建议先使用 Pareto 筛选，而不是凭主观权重拼一个总分：

- H3 置信度更高。
- 界面几何更合理。
- 严重碰撞更少。
- 界面面积和接触更合理。
- Rosetta 和 PRODIGY 没有明显的物理异常。

如果多个指标相互冲突，保留冲突信息，不要强行制造一个看似精确的排名。

## **12. GROMACS：Top 2–3 候选进行 MD**

### **12.1 安装与检查**

先检查环境是否已有 GROMACS：

```
which gmx
gmx --version
```

如果没有，且 Notebook 提供 Conda/Mamba：

```
mamba install -c conda-forge gromacs
```

如果没有 Mamba，不要直接覆盖 Protenix 环境的 CUDA/PyTorch 依赖；单独创建 MD 环境或使用已有系统 GROMACS。

### **12.2 结构准备**

每个候选独立建立目录：

```
mkdir -p $ROOT/gromacs/candidate_01
cd $ROOT/gromacs/candidate_01

cp $ROOT/structures/pdb/candidate_01.pdb complex.pdb
```

先检查结构：

- 仅保留 VHH 和抗原的蛋白质原子。
- 去除预测模型产生的非必要水分子。
- 处理缺失原子、异常残基和不合理链断点。
- 确保没有不受支持的残基修饰。
- 确保 VHH 和抗原的链 ID 正确。

### **12.3 生成拓扑**

本次固定 AMBER99SB-ILDN + TIP3P：

```
gmx pdb2gmx \
  -f complex.pdb \
  -o processed.gro \
  -p topol.top \
  -ff amber99sb-ildn \
  -water tip3p
```

如果 GROMACS 没有该力场，或残基不被识别，应先解决力场兼容问题，不能随意换成另一个力场后仍将结果视为同一实验。

### **12.4 盒子与溶剂**

```
gmx editconf \
  -f processed.gro \
  -o boxed.gro \
  -c -d 1.0 \
  -bt dodecahedron

gmx solvate \
  -cp boxed.gro \
  -cs spc216.gro \
  -o solvated.gro \
  -p topol.top
```

注意：`spc216.gro` 是 GROMACS 常用的水分子初始坐标文件，不代表最终水模型就是 SPC。实际水模型由拓扑中的 TIP3P 参数决定。

### **12.5 加离子**

创建 `ions.mdp`：

```
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 500
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
```

执行：

```
gmx grompp \
  -f ions.mdp \
  -c solvated.gro \
  -p topol.top \
  -o ions.tpr

gmx genion \
  -s ions.tpr \
  -o ions.gro \
  -p topol.top \
  -pname NA \
  -nname CL \
  -neutral \
  -conc 0.15
```

按提示选择水分子组（通常为 `SOL`）。

### **12.6 能量最小化**

`em.mdp`：

```
integrator    = steep
emtol         = 1000.0
emstep        = 0.01
nsteps        = 50000
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = 1.0
rvdw          = 1.0
pbc           = xyz
```

```
gmx grompp \
  -f em.mdp \
  -c ions.gro \
  -p topol.top \
  -o em.tpr

gmx mdrun -deffnm em
```

如果最小化不收敛，先检查结构碰撞、拓扑和初始构象，不要直接跳到 MD。

### **12.7 NVT 平衡**

`nvt.mdp`：

```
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
```

```
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt
```

### **12.8 NPT 平衡**

`npt.mdp`：

```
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
tau-p            = 2.0
ref-p            = 1.0
compressibility = 4.5e-5
pbc             = xyz
```

```
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -deffnm npt
```

### **12.9 10 ns 生产模拟**

`md.mdp`：

```
integrator      = md
dt              = 0.002
nsteps          = 5000000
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
```

运行：

```
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md_10ns.tpr

gmx mdrun \
  -deffnm md_10ns \
  -nb gpu
```

如果 GPU 后端不支持或运行失败，先去掉 `-nb gpu` 测试 CPU 版本。不要让 GPU 加速设置成为整个流程的阻塞点。

### **12.10 延长规则**

10 ns 后检查轨迹：

```
gmx rms -s md_10ns.tpr -f md_10ns.xtc -o rmsd.xvg
gmx rmsf -s md_10ns.tpr -f md_10ns.xtc -o rmsf.xvg
gmx gyrate -s md_10ns.tpr -f md_10ns.xtc -o gyrate.xvg
```

此外，针对 VHH–抗原界面单独分析：

- H3 RMSD 和 RMSF。
- 界面接触数量随时间的变化。
- 关键氢键占有率。
- 关键盐桥是否丢失。
- VHH 与抗原是否出现相对分离。
- 温度、压力、能量是否稳定。

如果未达到预设稳定性标准，每次延长 5 ns：

```
gmx convert-tpr \
  -s md_10ns.tpr \
  -extend 5000 \
  -o md_15ns.tpr

gmx mdrun \
  -s md_15ns.tpr \
  -cpi md_10ns.cpt \
  -deffnm md_15ns \
  -append
```

注意 `-extend 5000` 的单位是 ps，即延长 5 ns。

10–15 ns 只能作为初步稳定性筛选，不足以证明热力学收敛。如果计算资源允许，建议最终 Top 1–2 候选各跑两条独立重复轨迹。

GROMACS 官方流程也是 topology → solvation → ion addition → energy minimization → equilibration → production MD。

[image](https://www.google.com/s2/favicons?domain=https://manual.gromacs.org\&sz=32)

GROMACS 2026-beta documentation+2



## **13. 最终 native validation**

只有在预测、Rosetta、评分和 MD 全部完成后，才使用：

```
$ROOT/reference_private/1OP9.cif
```

将 1OP9 转换为 native PDB：

```
gmx --version
```

更推荐用 Biopython 转换，并且仅保留 Chain A 和 Chain B 的蛋白质原子。需要注意原始实验结构的残基缺失、插入码、氢原子和原子命名；不要为了方便而随意删除不匹配残基。

### **13.1 统一链 ID**

Native：

- Chain A = VHH。
- Chain B = antigen。

预测：

- Chain H = VHH。
- Chain A = antigen。

将预测结构链重新命名为：

- H → A
- A → B

之后才比较。

### **13.2 DockQ**

安装：

```
pip install DockQ
```

运行：

```
DockQ model_renamed.pdb native_1OP9.pdb
```

DockQ 可以计算复合物 docking quality，并输出与界面 RMSD、配体 RMSD 等相关的结果。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub



### **13.3 最终指标**

| 指标                         | 评价对象           |
| -------------------------- | -------------- |
| DockQ                      | 复合物整体对接质量      |
| iRMSD                      | 界面骨架偏差         |
| LRMSD                      | 抗体相对于抗原的位姿偏差   |
| CDR-H3 RMSD                | 核心识别环准确性       |
| Interface contact recovery | 原生界面接触恢复程度     |
| BSA difference             | 预测界面与实验界面的面积差异 |

计算 RMSD 时，必须先在抗原骨架上进行结构对齐，再计算抗体位姿和 H3 偏差。否则全复合物直接叠合可能掩盖结合姿势的错误。

## **14. 最终排名和结果表**

不要人为设置一个没有依据的综合分数。建议输出两张表。

**表 A：预测和物理合理性**

| Candidate | H3 confidence | Interface geometry | Rosetta | PRODIGY | MD stability |
| --------- | ------------- | ------------------ | ------- | ------- | ------------ |

**表 B：Native validation**

| Candidate | DockQ | iRMSD | LRMSD | H3 RMSD | Contact recovery |
| --------- | ----- | ----- | ----- | ------- | ---------------- |

最终报告分别给出：

1. Protenix 原始预测表现。
2. Rosetta 修复前后变化。
3. 多工具评分的一致性与冲突。
4. MD 稳定性。
5. Native validation 的结构准确性。

特别注意：Rosetta 的能量更低、PRODIGY 预测 KD 更高或更低、MD RMSD 更小，都不等于结构更接近 native。最终准确性以实验结构对齐比较为准。

## **15. 执行优先级：不要一次性消耗完 36 小时 GPU 配额**

## **推荐执行顺序**

1. **第一阶段：GPU Notebook**

   硬件检查、Protenix 安装、权重下载、1OP9 FASTA、MSA、1 个 seed pilot。

   必须先通过
2. **第二阶段：GPU Notebook**

   5 seeds × 1 sample，保存原始结构和完整日志。
3. **第三阶段：CPU Notebook**

   结构检查、Rosetta、PRODIGY、候选筛选。
4. **第四阶段：GPU Notebook**

   只对 Top 2–3 候选进行 GROMACS 10 ns。
5. **第五阶段：CPU Notebook**

   轨迹分析、DockQ、native validation、汇总结果。

## **16. 最终验收清单**

**Workflow 验收进度**

# **13/13**（2026-11-16 全部完成；Rosetta 于同日补做：PyRosetta 2026.39 约束 FastRelax(§10.3)×3 nstruct + InterfaceAnalyzer(§11.1, H_A) 修复前后，存 $ROOT/rosetta 与 results/rosetta_scoring.csv，回传 downloads/rosetta_results.tar.gz。注：为受坐标约束整体 FastRelax，非 H3-only backbone remodeling）

CUDA 正常，Protenix 环境和版本已记录

1OP9 Chain A / B 序列长度分别为 121 / 130 aa

预测 JSON 只包含序列，没有实验结构坐标

MSA 成功生成，两个 unpaired MSA 路径有效

Protenix v1 checkpoint 下载完成

5 个 seeds 预测结果保存完整

预测初筛没有使用 native RMSD 或 DockQ

CDR-H3 编号与 PDB residue mapping 已核实

Rosetta 修复前后结构均已保存 ✅（2026-11-16：orig×6 + relaxed×18 PDB）

PRODIGY 与 Rosetta InterfaceAnalyzer 评分已保存

Top 2–3 候选 MD 轨迹已完成或记录延长原因

最终 native validation 完成

所有结果和日志已回传本地

**参考官方文档：**

- [Protenix 官方仓库与模型版本](https://github.com/bytedance/Protenix?utm_source=chatgpt.com)
- [安装和推理说明](https://github.com/bytedance/Protenix/blob/main/docs/training_inference_instructions.md?utm_source=chatgpt.com)
- [输入 JSON 格式](https://github.com/bytedance/Protenix/blob/main/docs/infer_json_format.md?utm_source=chatgpt.com)
- [1OP9 实验结构](https://www.rcsb.org/structure/1OP9?utm_source=chatgpt.com)
- [Rosetta Relax](https://docs.rosettacommons.org/docs/latest/application_documentation/structure_prediction/relax?utm_source=chatgpt.com)
- [GROMACS 官方入门](https://manual.gromacs.org/documentation/current/user-guide/getting-started.html?utm_source=chatgpt.com)

**最后一个重要的执行边界：** 以上 Protenix、MSA、PRODIGY、GROMACS 命令是可在相应依赖和权限满足时执行的命令；Rosetta H3-only backbone remodeling 还需要根据实际候选生成 residue mapping 和 MoveMap，不能把整体 FastRelax 冒充成已经完成的 H3 专项修复。你当前无需先安装所有软件，先跑通 Protenix v1 + MSA + 一个 seed，再按实际输出锁定后续脚本。
