# ModelScope Notebook 执行说明（Phase 1/2）

## 启动实例
1. https://www.modelscope.cn/my/mynotebook → 启动 **NVIDIA GPU** 实例（免费 36h，约 A10 24G）。
2. 镜像选 PyTorch 2.x / **Python ≥3.10（≤3.12）**。
3. 注意：**1 小时无网页操作会自动关机**——长任务（MSA/推理）运行时保持页面打开，跑完立刻回来看。

## 上传脚本
JupyterLab 左侧文件浏览器，把本地 `remote/` 整个文件夹拖入 `/mnt/workspace/`。
若拖入的是单个文件，确保它们在 `/mnt/workspace/remote/` 下。

若运行时报 `$'\r': command not found`（Windows 换行符），先执行：
```bash
sed -i 's/\r$//' /mnt/workspace/remote/*.sh
```

## 执行（JupyterLab → Terminal，工作目录任意）
```bash
bash /mnt/workspace/remote/phase1_gpu.sh      # §2–§8.1：环境/安装/序列/JSON/MSA/seed101 pilot
bash /mnt/workspace/remote/phase2_gpu.sh      # §8.2：seeds 101–105 × 1 sample（pilot 通过后再跑）
bash /mnt/workspace/remote/collect.sh         # 打包状态 → 下载 status_*.tar.gz 回本地
bash /mnt/workspace/remote/phase5_cpu.sh      # §12.10+§13：轨迹分析 + native validation（CPU/GPU 均可）
```

- 脚本**幂等**：中断/关机后重启实例，重跑同一命令自动从断点续跑（已下载的 CIF、MSA、已完成的 seed 都会跳过）。
- 任何一步失败脚本立即停（`[PHASE1-FAIL]`）。排查时先查看终端最后约 40 行。
- 预计耗时：安装 5–10 min；MSA 5–20 min；每 seed 推理 5–20 min（首次会先下载数 GB 权重到 `/mnt/workspace/AbAg_1OP9/hf_cache`）。

## 回传
`collect.sh` 生成的 `status_*.tar.gz` 下载到 `downloads/`。

## 关键约束（来自 workflow.md）
- 预测阶段**不读** `reference_private/`（1OP9.cif 仅用于提序列，坐标在最终验证才解封）。
- 不跑 `protenix mt` / `protenix prep`，`--use_template false`。
- 模型固定 `protenix_base_20250630_v1.0.0`（Protenix v1），seeds 101–105 × 1 sample。
