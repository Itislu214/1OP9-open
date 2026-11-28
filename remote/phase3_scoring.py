#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase 3a 免授权评分（workflow §10–11 替代实现）：
- ANARCI IMGT 编号（失败则正则回退）定位 CDR-H3，取各候选 H3 区 pLDDT
- PRODIGY 界面亲和力（ΔG、Kd）
- 合并 §9 screening.json → results/scoring_free.csv + top3.txt
不使用 native 结构。"""
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO

ROOT = Path("/mnt/workspace/AbAg_1OP9")
PY = sys.executable
PARSER = MMCIFParser(QUIET=True)


def get_h3_imgt_range(seq):
    """返回 (start0, end0) H3 在序列中的 0-based 闭区间。优先 ANARCI，失败用 motif。"""
    try:
        import anarci
        res = anarchi_run(seq)
        if res:
            return res
    except Exception as e:
        print("ANARCI unavailable:", e)
    # 回退：FR3 末 Cys … WG[GAQ] motif（IMGT 104 C → 118 W）
    tail = seq[-40:]
    m = re.search(r"C([^C]{5,25})WG[GAQ]", tail)
    if not m:
        raise RuntimeError("H3 motif not found in " + seq)
    idx_tail_start = len(seq) - 40
    s = idx_tail_start + m.start(1)
    e = idx_tail_start + m.end(1) - 1
    return s, e


def anarci_run(seq):
    import anarci
    out = anarci.run_anarci([(None, seq)], scheme="imgt", assign_germline=False)
    numbering = out[0][0][0] if out and out[0] and out[0][0] else None
    if not numbering:
        return None
    # IMGT: H3 = 105..117（含插入 105.x-117.x），终止于 118 W
    h3_idx = [i for i, (pos, aa) in enumerate(numbering) if pos[0] == 105]
    w_idx = [i for i, (pos, aa) in enumerate(numbering) if pos[0] == 118]
    if not h3_idx or not w_idx:
        return None
    return h3_idx[0], w_idx[0] - 1


def cif_to_pdb(cif: Path, pdb_out: Path):
    s = PARSER.get_structure("x", str(cif))
    io = PDBIO()
    io.set_structure(s)
    io.save(str(pdb_out))


def main():
    seq = "".join(l.strip() for l in open(ROOT / "input/vhh.fasta") if not l.startswith(">"))
    h3s, h3e = get_h3_imgt_range(seq)
    print(f"H3 residues (0-based seq idx): {h3s}..{h3e}  len={h3e - h3s + 1}")

    rows = json.load(open(ROOT / "results/screening.json"))
    work = ROOT / "scoring"
    work.mkdir(exist_ok=True)
    for r in rows:
        cif = Path(r["cif"])
        pdb = work / (r["candidate"] + ".pdb")
        cif_to_pdb(cif, pdb)
        # PRODIGY
        try:
            prodigy_bin = str(ROOT / "venv_cpu/bin/prodigy")
            p = subprocess.run([prodigy_bin, str(pdb)], capture_output=True, text=True, timeout=120)
            txt = p.stdout + p.stderr
            m = re.search(r"binding affinity \(kcal\.mol-1\):\s*(-?[0-9.]+)", txt)
            kd = re.search(r"dissociation constant \(M\)[^:]*:\s*([0-9.eE+-]+)", txt)
            r["prodigy_dG"] = m.group(1) if m else ""
            r["prodigy_Kd"] = kd.group(1) if kd else ""
            print(r["candidate"], "PRODIGY:", (m.group(1) if m else "?"), (kd.group(1) if kd else ""))
        except FileNotFoundError:
            print("prodigy not installed")
        # H3 pLDDT：H 链按顺序第 h3s..h3e 个残基
        s = PARSER.get_structure("x", str(cif))
        chain_h = [c for c in s[0] if c.id == "H"][0]
        h3res = list(chain_h)[h3s:h3e + 1]
        bs = [a.bfactor for res in h3res for a in res.get_atoms()]
        r["h3_plddt"] = round(sum(bs) / len(bs), 2)
        r["h3_len"] = h3e - h3s + 1
        print(r["candidate"], "H3 pLDDT:", r["h3_plddt"], "len", r["h3_len"])

    # 排序：ipTM 优先，次 PRODIGY ΔG（越小越好），再次 contacts
    def key(r):
        try:
            dg = float(r.get("prodigy_dG") or 0) or 0
        except ValueError:
            dg = 0
        return (-(r.get("iptm") or 0), dg, -(r.get("interface_contacts_5A") or 0))

    rows.sort(key=key)
    cols = ["candidate", "plddt", "iptm", "ptm", "h3_plddt", "h3_len",
            "interface_contacts_5A", "bsa_A2", "clashes_2.2A",
            "prodigy_dG", "prodigy_Kd",
            "rosetta_dG", "cif"]
    with open(ROOT / "results/scoring_free.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    top3 = [r["candidate"] for r in rows[:3]]
    (ROOT / "results/top3.txt").write_text("\n".join(top3))
    print("TOP3:", top3)
    print("saved", ROOT / "results/scoring_free.csv")


if __name__ == "__main__":
    main()
