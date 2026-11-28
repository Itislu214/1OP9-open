#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase 5b — native validation（workflow §13，预测/评分/MD 全部完成后解封 1OP9）：
- reference_private/1OP9.cif → native PDB（Chain A=VHH, Chain B=antigen，仅蛋白原子）
- 预测链重命名 H→A(VHH), A→B(antigen)
- DockQ（含 iRMSD/LRMSD/fnat/Fnonnat）
- CDR-H3 RMSD：先抗原 CA 叠合 → 变换应用到 VHH → H3 区 CA RMSD（序列对齐定位）
- BSA（freesasa，分离链独立 SASA）：model vs native 差值
产出 results/phase5/native_validation.csv + validation/*.pdb + DockQ 原始输出"""
import csv
import json
import re
import subprocess
import urllib.request
from pathlib import Path

import freesasa
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.Align import PairwiseAligner

ROOT = Path("/mnt/workspace/AbAg_1OP9")
OUT = ROOT / "results/phase5"
VAL = ROOT / "validation"
PARSER = MMCIFParser(QUIET=True)
PDBP = PDBParser(QUIET=True)
STD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def chain_seq(chain):
    """[(res, 1letter)] 只保留标准氨基酸残基"""
    out = []
    for res in chain:
        try:
            aa = protein_letters_3to1[res.resname.strip()]
        except KeyError:
            continue
        if res.id[0] == " " and aa in STD_AA:
            out.append((res, aa))
    return out


def keep_protein(structure):
    """仅保留标准氨基酸残基（原位修改）"""
    model = next(structure.get_models())
    for chain in list(model):
        for res in list(chain):
            keep = False
            try:
                keep = res.id[0] == " " and protein_letters_3to1[res.resname.strip()] in STD_AA
            except KeyError:
                pass
            if not keep:
                chain.detach_child(res.id)
    return structure


def save(structure, path):
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(path))


def sasa_of(path):
    return freesasa.calc(freesasa.Structure(str(path))).totalArea()


def bsa_of(pdb_path, stem):
    """BSA = SASA(A) + SASA(B) - SASA(AB)；分离链文件写到 validation/"""
    s = PDBP.get_structure("x", str(pdb_path))
    model = next(s.get_models())
    vals = []
    for ch in list(model):
        single = PDBP.get_structure("x", str(pdb_path))
        m0 = next(single.get_models())
        for c in list(m0):
            if c.id != ch.id:
                m0.detach_child(c.id)
        p = VAL / f"{stem}_{ch.id}.pdb"
        save(single, p)
        vals.append(sasa_of(p))
    return vals[0] + vals[1] - sasa_of(pdb_path), vals


def get_h3_range(seq):
    """与 phase3_scoring.py 相同 motif 定位（IMGT 104C … 118W），返回 0-based 闭区间"""
    m = re.search(r"C([^C]{5,25})WG[GAQ]", seq[-40:])
    if not m:
        raise RuntimeError("H3 motif not found")
    s = len(seq) - 40 + m.start(1)
    return s, len(seq) - 40 + m.end(1) - 1


def align_map(seq_a, seq_b):
    """seq_a 每位置 → seq_b 位置（-1 无对应），全局比对"""
    aligner = PairwiseAligner(mode="global")
    aln = aligner.align(seq_a, seq_b)[0]
    m = [-1] * len(seq_a)
    for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        for i in range(a1 - a0):
            m[a0 + i] = b0 + i
    return m


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    VAL.mkdir(parents=True, exist_ok=True)

    # ---- native：解封 1OP9
    cif = ROOT / "reference_private/1OP9.cif"
    if not cif.exists():
        cif = VAL / "1OP9.cif"
        if not cif.exists():
            print("reference_private 无 1OP9.cif → 从 RCSB 下载")
            urllib.request.urlretrieve("https://files.rcsb.org/download/1OP9.cif", cif)
    nat = PARSER.get_structure("nat", str(cif))
    keep_protein(nat)
    nat0 = next(nat.get_models())
    nchains = {c.id: len(chain_seq(c)) for c in nat0}
    print("native chains(residues):", nchains)
    for c in list(nat0):
        if c.id not in ("A", "B"):
            nat0.detach_child(c.id)
    save(nat, VAL / "native_1OP9.pdb")
    bsa_native, _ = bsa_of(VAL / "native_1OP9.pdb", "native")

    rows = json.load(open(ROOT / "results/screening.json"))
    results = []
    for r in rows:
        cand = r["candidate"]
        row = {"candidate": cand}
        try:
            # ---- model：链重命名 H→A, A→B
            mod = PARSER.get_structure("m", r["cif"])
            keep_protein(mod)
            m0 = next(mod.get_models())
            mchains = {c.id: c for c in m0}
            vh, ag = mchains["H"], mchains["A"]
            m0.detach_child("H")
            m0.detach_child("A")
            vh.id, ag.id = "A", "B"
            m0.add(vh)
            m0.add(ag)
            mod_pdb = VAL / f"{cand}_renamed.pdb"
            save(mod, mod_pdb)

            # ---- DockQ（venv 内二进制绝对路径；--json 优先，文本解析兜底）
            dockq_bin = str(ROOT / "venv_cpu/bin/DockQ")
            jpath = Path(f"/tmp/{cand}_dockq.json")
            p = subprocess.run([dockq_bin, str(mod_pdb), str(VAL / "native_1OP9.pdb"),
                                "--json", str(jpath)],
                               capture_output=True, text=True, timeout=300)
            (VAL / f"{cand}_dockq.txt").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
            txt = p.stdout
            try:
                jd = json.load(open(jpath))
                entry = (jd.get("best_result") or {}).get("AB")
                if entry is None:
                    for k, v in (jd.items() if isinstance(jd, dict) else []):
                        if isinstance(v, dict) and "dockq" in v:
                            entry = v
                            break
                if entry:
                    for src, dst in [("DockQ", "dockq"), ("iRMSD", "irmsd"), ("LRMSD", "lrmsd"),
                                     ("fnat", "fnat"), ("fnonnat", "fnonnat")]:
                        if src in entry:
                            row[dst] = round(float(entry[src]), 4)
            except (json.JSONDecodeError, ValueError, OSError):
                pass

            # ---- H3 RMSD：抗原 CA 叠合(model→native) → 变换应用全 model → H3 CA RMSD
            seq_m = "".join(a for _, a in chain_seq(mod[0]["A"]))
            h3s, h3e = get_h3_range(seq_m)
            ag_m, ag_n = chain_seq(mod[0]["B"]), chain_seq(nat[0]["B"])
            m2n = align_map("".join(a for _, a in ag_m), "".join(a for _, a in ag_n))
            pairs = [(ag_m[i][0]["CA"], ag_n[j][0]["CA"]) for i, j in enumerate(m2n)
                     if j >= 0 and "CA" in ag_n[j][0]]
            sup = Superimposer()
            sup.set_atoms([b for _, b in pairs], [a for a, _ in pairs])  # native 参考
            rot, tran = sup.rotran
            for atom in mod.get_atoms():
                atom.coord = atom.coord.dot(rot) + tran
            vh_m, vh_n = chain_seq(mod[0]["A"]), chain_seq(nat[0]["A"])
            vm2n = align_map("".join(a for _, a in vh_m), "".join(a for _, a in vh_n))
            h3pairs = [(vh_m[i][0]["CA"], vh_n[j][0]["CA"])
                       for i in range(h3s, h3e + 1)
                       if (j := vm2n[i]) >= 0 and "CA" in vh_n[j][0]]
            d2 = [float(((a.coord - b.coord) ** 2).sum()) for a, b in h3pairs]
            row["h3_rmsd_A"] = round((sum(d2) / len(d2)) ** 0.5, 3) if d2 else ""
            row["h3_pairs"] = len(h3pairs)
            row["ag_fit_rmsd_A"] = round(sup.rms, 3)

            # ---- BSA model vs native
            bsa_model, _ = bsa_of(mod_pdb, cand)
            row["bsa_model_A2"] = round(bsa_model, 1)
            row["bsa_native_A2"] = round(bsa_native, 1)
            row["bsa_diff_A2"] = round(bsa_model - bsa_native, 1)
        except Exception as e:
            row["error"] = f"{type(e).__name__}: {e}"
        results.append(row)
        print(cand, "->", {k: v for k, v in row.items() if k != "candidate"})

    cols = ["candidate", "dockq", "irmsd", "lrmsd", "fnat", "fnonnat",
            "h3_rmsd_A", "h3_pairs", "ag_fit_rmsd_A",
            "bsa_model_A2", "bsa_native_A2", "bsa_diff_A2", "error"]
    with open(OUT / "native_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(results)
    print("saved", OUT / "native_validation.csv")


if __name__ == "__main__":
    main()
