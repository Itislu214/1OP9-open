#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase 6 (workflow §10.3 + §11.1)：单候选 Rosetta 修复+界面打分。

用法: python phase6_rosetta.py <candidate.pdb>
产出（$ROOT/rosetta/、$ROOT/results/rosetta_json/）:
  - <cand>_orig.pdb / fastrelax/<cand>_relaxed.pdb（修复前后结构）
  - <cand>.json（IAM dG/dSASA 修复前后 + relax 总分）
链对自动识别：与 input/vhh.fasta 序列最匹配的链 = VHH，另一条 = 抗原。
"""
import faulthandler
import json
import os
import sys
from pathlib import Path

faulthandler.enable()

ROOT = Path(os.environ.get("ABAG_ROOT", "/mnt/workspace/AbAg_1OP9"))
FASTA = ROOT / "input/vhh.fasta"

import pyrosetta
from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
from pyrosetta.rosetta.core.scoring import get_score_function


def init():
    # §10.3 等效选项：quick relax + 起始坐标约束（coord_cst_stdev 0.5）；nstruct 由外层循环 3 次实现
    pyrosetta.init(extra_options=(
        "-mute all -ignore_unrecognized_res true "
        "-relax:quick -relax:constrain_relax_to_start_coords -coord_cst_stdev 0.5 "
        "-ex1 -ex2"))


def vhh_seq():
    return "".join(l.strip() for l in open(FASTA) if not l.startswith(">")).upper()


def chain_ids(pose):
    return [pose.pdb_info().chain(i) for i in range(1, pose.size() + 1)]


def pick_vhh_chain(pose):
    """返回 (vhh_chain, ag_chain)：按与 VHH fasta 的残基重合度判别。"""
    seq = vhh_seq()
    best, best_hit = None, -1
    chains = sorted(set(chain_ids(pose)))
    assert len(chains) == 2, f"expect 2 chains, got {chains}"
    # 逐链切片取序列（chain 字母 → 残基列表）
    info = {}
    for i in range(1, pose.size() + 1):
        info.setdefault(pose.pdb_info().chain(i), []).append(pose.residue(i).name1())
    for c, resn in info.items():
        cs = "".join(resn).upper()
        hit = sum(1 for a, b in zip(cs, seq) if a == b) / max(len(seq), len(cs))
        if hit > best_hit:
            best, best_hit = c, hit
    other = [c for c in chains if c != best][0]
    print(f"chain match: VHH={best} (identity~{best_hit:.2f}) antigen={other}", flush=True)
    return best, other


def analyze(pose, iface):
    iam = InterfaceAnalyzerMover()
    iam.set_interface(iface)
    iam.set_pack_input(True)
    iam.set_pack_separated(False)
    iam.apply(pose)
    out = {"interface": iface}
    for key, names in {
        "dG_separated": ["get_interface_dG"],
        "dSASA_int": ["get_interface_delta_sasa", "get_interface_dSASA"],
        "complex_energy": ["get_complex_energy"],
        "separated_interface_energy": ["get_separated_interface_energy"],
        "delta_hbond_unsat": ["get_interface_delta_hbond_unsat"],
    }.items():
        for n in names:
            if hasattr(iam, n):
                try:
                    out[key] = float(getattr(iam, n)())
                    break
                except Exception as e:
                    out[key] = f"ERR:{e}"
    return out


def main():
    pdb = Path(sys.argv[1]).resolve()
    cand = pdb.stem
    init()
    sfxn = get_score_function()
    pose = pyrosetta.pose_from_pdb(str(pdb))
    vh, ag = pick_vhh_chain(pose)
    iface = f"{vh}_{ag}"

    before = {"total_score": float(sfxn(pose)), **analyze(pose, iface)}
    print("BEFORE " + json.dumps(before), flush=True)

    from pyrosetta.rosetta.protocols.relax import FastRelax
    best, best_score, poses = None, None, []
    relax_dir = ROOT / "rosetta/fastrelax"
    relax_dir.mkdir(parents=True, exist_ok=True)
    for n in range(3):  # nstruct 3
        p = pose.clone()
        relax = FastRelax()
        try:
            relax.constrain_relax_to_start_coords(True)
        except Exception:
            pass  # 依赖 init 选项
        relax.set_scorefxn(sfxn)
        relax.apply(p)
        sc = float(sfxn(p))
        poses.append(sc)
        p.dump_pdb(str(relax_dir / f"{cand}_r{n}.pdb"))  # 每个 nstruct 立即落盘
        print(f"RELAX nstruct{n} score={sc:.1f}", flush=True)
        if best_score is None or sc < best_score:
            best, best_score = p.clone(), sc

    after = {"total_score": best_score, **analyze(best, iface)}
    print("AFTER " + json.dumps(after), flush=True)

    rosetta_dir = ROOT / "rosetta"
    (rosetta_dir / "fastrelax").mkdir(parents=True, exist_ok=True)
    pose.dump_pdb(str(rosetta_dir / f"{cand}_orig.pdb"))
    best.dump_pdb(str(rosetta_dir / "fastrelax" / f"{cand}_relaxed.pdb"))

    result = {"candidate": cand, "pdb": str(pdb), "before": before, "after": after,
              "relax_nstruct_scores": poses}
    out_json = ROOT / "results/rosetta_json"
    out_json.mkdir(parents=True, exist_ok=True)
    (out_json / f"{cand}.json").write_text(json.dumps(result, indent=1))
    print("DONE", json.dumps(result))


if __name__ == "__main__":
    main()
