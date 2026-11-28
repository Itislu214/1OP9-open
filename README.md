# 1OP9 — VHH–溶菌酶复合物计算预测与验证全流程

以 1OP9（骆驼 VHH HL6 × 人溶菌酶 C）为对象的端到端结构生物学计算工作流：**Protenix v1 预测 → 结构初筛 → Rosetta 约束修复 → Rosetta/PRODIGY 评分 → GROMACS 10 ns MD → native 实验结构验证**。本报告对应 2026-11-16 完成的实验。

## 最终结论速览

| 项 | 结果 |
|---|---|
| 预测质量 | 6 候选 pLDDT 95.3–95.7，ipTM 0.909–0.916 |
| Native 验证 | DockQ 0.845–0.904（全部高质量 >0.8），iRMSD 0.51–0.71 Å，fnat 0.79–0.85 |
| MD（Top3，PBC 修正后） | 骨架 RMSD 末值 ≤0.135 nm，未观察到解离 |
| Rosetta（修复前→后 dG） | -63.5~-86.8 → -37.7~-40.4 REU（dSASA 微变，界面几何保持） |
| 推荐 | **pilot**（ipTM 最高，10 ns 内未观察到解离）；准确性优先则 seed_103/105（DockQ 最高，未跑 MD） |

工具间分歧（按 workflow §14 分别报告）：PRODIGY 最优为 seed_103、DockQ 最优为 seed_105——置信度指标与最终结构准确性不完全一致。

## 目录结构

```
workflow.md            主计划（全流程设计 + 执行边界 + 验收记录 13/13）
results_final.md       最终汇总表 A/B + 六条结论
results/               关键数值产物（CSV）
  rosetta_scoring.csv    Rosetta InterfaceAnalyzer 修复前后（6 候选）
  scoring_free.csv       PRODIGY/初筛评分
  native_validation.csv  DockQ/iRMSD/LRMSD/fnat/BSA 差
  md_analysis.csv        10ns MD 轨迹分析（PBC 修正后）
remote/                实例侧执行脚本（phase1–6：环境/MSA/预测/评分/MD/验证/Rosetta）

summarize_results.py    从发布数据生成结果表
```

## 复现要点

- 预测：Protenix v1（`protenix_base_20250630_v1.0.0`），seeds 101–105，无模板、不使用实验坐标（验证阶段才解封 `reference_private/1OP9.cif`）
- 1OP9 在模型训练截止前已公开。本实验属于无显式模板输入的流程验证。
- 结果表：运行 `python summarize_results.py`，从仓库内的 CSV生成两张 Markdown 表。
- Rosetta：PyRosetta 2026.39，约束 FastRelax（quick，coord_cst 0.5，nstruct 3）+ InterfaceAnalyzer（H_A，pack_input）——注意为整体约束 FastRelax，非 H3-only remodeling
- MD：GROMACS 2026.3，10 ns；轨迹分析须 `-pbc mol -center` 修正周期伪影； thermostat 用 Nose-Hoover（2026.3 V-rescale 存在崩溃缺陷）

## 许可说明

本项目原创脚本与软件文档采用 [MIT 许可](LICENSE)。第三方工具、数据和工具生成的输出适用各自的使用条款。

Rosetta/PyRosetta 需按其许可单独获取。仓库提供调用脚本与评分结果。实验结构来自 [RCSB PDB 1OP9](https://www.rcsb.org/structure/1OP9)。

## 致谢

执行环境：ModelScope 免费 Notebook（CPU 长期实例 + NVIDIA V100）。完整执行历史与排障记录见 `workflow.md` 验收段。
