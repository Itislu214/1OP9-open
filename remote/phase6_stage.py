#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase 6 分阶段版（规避 IAM×relaxed-pose 段错误）：
  A: IAM 修复前 + dump 原始 PDB
  B: FastRelax nstruct3（每 nstruct 落盘）
  C: 新进程读最优 relaxed PDB → IAM 修复后
用法: phase6_stage.py <stage:A|B|C> <candidate名>
"""
import faulthandler
import json
import os
import sys
from pathlib import Path

faulthandler.enable()

ROOT = Path(os.environ.get("ABAG_ROOT", "/mnt/workspace/AbAg_1OP9"))
FASTA = ROOT / "input/vhh.fasta"
STAGE, CAND = sys.argv[1], sys.argv[2]
WORK = ROOT / "results/rosetta_json"
RELAX = ROOT / "rosetta/fastrelax"
for d in (WORK, RELAX, ROOT / "rosetta"):
    d.mkdir(parents=True, exist_ok=True)

import pyrosetta
from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
from pyrosetta.rosetta.core.scoring import get_score_function


def init():
    pyrosetta.init(extra_options=(
        "-mute all -ignore_unrecognized_res true "
        "-relax:quick -relax:constrain_relax_to_start_coords -coord_cst_stdev 0.5 "
        "-ex1 -ex2"))


def vhh_seq():
    return "".join(l.strip() for l in open(FASTA) if not l.startswith(">")).upper()


def iface_of(pose):
    seq = vhh_seq()
    info = {}
    for i in range(1, pose.size() + 1):
        info.setdefault(pose.pdb_info().chain(i), []).append(pose.residue(i).name1())
    best, best_hit = None, -1
    for c, resn in info.items():
        cs = "".join(resn).upper()
        hit = sum(1 for a, b in zip(cs, seq) if a == b) / max(len(seq), len(cs))
        if hit > best_hit:
            best, best_hit = c, hit
    other = [c for c in info if c != best][0]
    print(f"VHH={best}(~{best_hit:.2f}) antigen={other}", flush=True)
    return f"{best}_{other}"


def analyze(pose, iface, pack_input=True):
    iam = InterfaceAnalyzerMover()
    iam.set_interface(iface)
    iam.set_pack_input(pack_input)
    iam.set_pack_separated(False)
    iam.apply(pose)
    out = {}
    for key, names in {
        "dG_separated": ["get_interface_dG"],
        "dSASA_int": ["get_interface_delta_sasa"],
        "complex_energy": ["get_complex_energy"],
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


def part(name):
    return WORK / f"{CAND}.{name}.json"


def main():
    init()
    sfxn = get_score_function()
    pdb = ROOT / "scoring" / f"{CAND}.pdb"

    if STAGE == "A":
        pose = pyrosetta.pose_from_pdb(str(pdb))
        iface = iface_of(pose)
        d = {"candidate": CAND, "interface": iface,
             "before": {"total_score": float(sfxn(pose)), **analyze(pose, iface)}}
        pose.dump_pdb(str(ROOT / "rosetta" / f"{CAND}_orig.pdb"))
        part("A").write_text(json.dumps(d))
        print("A_DONE " + json.dumps(d), flush=True)

    elif STAGE == "B":
        pose = pyrosetta.pose_from_pdb(str(pdb))
        from pyrosetta.rosetta.protocols.relax import FastRelax
        scores = {}
        for n in range(3):
            p = pose.clone()
            relax = FastRelax()
            try:
                relax.constrain_relax_to_start_coords(True)
            except Exception:
                pass
            relax.set_scorefxn(sfxn)
            relax.apply(p)
            sc = float(sfxn(p))
            scores[n] = sc
            p.dump_pdb(str(RELAX / f"{CAND}_r{n}.pdb"))
            print(f"B nstruct{n} score={sc:.1f}", flush=True)
        part("B").write_text(json.dumps(scores))
        print("B_DONE " + json.dumps(scores), flush=True)

    elif STAGE == "C":
        bs = json.loads(part("B").read_text())
        best_n = min(bs, key=bs.get)
        pose = pyrosetta.pose_from_pdb(str(RELAX / f"{CAND}_r{best_n}.pdb"))
        iface = iface_of(pose)
        d = {"candidate": CAND, "best_nstruct": best_n,
             "after": {"total_score": float(sfxn(pose)), **analyze(pose, iface)}}
        part("C").write_text(json.dumps(d))
        print("C_DONE " + json.dumps(d), flush=True)


if __name__ == "__main__":
    main()
