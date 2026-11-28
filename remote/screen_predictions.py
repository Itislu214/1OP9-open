#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""workflow.md §9 结构初筛 —— 不使用 native RMSD/DockQ/实验坐标。
输入：predictions/ 下 6 个候选（pilot + seed_101..105）
输出：results/screening.csv + screening.json
指标：每链 pLDDT(B-factor)、summary_confidence(plddt/iptm/ptm)、界面接触数(≤5Å 重原子)、
     BSA(freesasa 复合物-单链)、clash(≤2.2Å 非键重原子对)、链完整性。
"""
import csv
import json
import statistics
import tempfile
from pathlib import Path

from Bio.PDB import MMCIFParser, NeighborSearch, PDBIO, Select
import freesasa

ROOT = Path("/mnt/workspace/AbAg_1OP9")
PARSER = MMCIFParser(QUIET=True)


def chain_sasa(structure, chain_id):
    io = PDBIO()

    class OneChain(Select):
        def accept_chain(self, ch):
            return ch.id == chain_id

    io.set_structure(structure)
    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as f:
        tmp = f.name
    io.save(tmp, OneChain())
    area = freesasa.calc(freesasa.Structure(tmp)).totalArea()
    Path(tmp).unlink()
    return area


def screen_one(cif: Path):
    s = PARSER.get_structure("x", str(cif))
    model = s[0]
    chains = list(model)
    per_chain_plddt = {c.id: round(statistics.mean(a.bfactor for a in c.get_atoms()), 2)
                       for c in chains}
    heavy = [a for a in model.get_atoms() if a.element not in ("H", "D")]
    ns = NeighborSearch(heavy)
    contact_pairs, clash_pairs = set(), set()
    for a in heavy:
        for b in ns.search(a.coord, 5.0, level="A"):
            if a is b:
                continue
            ra, rb = a.get_parent(), b.get_parent()
            if ra == rb:
                continue
            same_chain = ra.get_parent().id == rb.get_parent().id
            if same_chain and abs(ra.id[1] - rb.id[1]) <= 1:
                continue
            key = frozenset((a.serial_number, b.serial_number))
            d2 = sum((x - y) ** 2 for x, y in zip(a.coord, b.coord)) ** 0.5
            if not same_chain:
                if d2 <= 5.0:
                    contact_pairs.add(key)
            if d2 <= 2.2:
                clash_pairs.add(key)
    # BSA（freesasa 只认 PDB：整结构转临时 PDB）
    io = PDBIO()
    io.set_structure(s)
    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as f:
        tmp = f.name
    io.save(tmp)
    total = freesasa.calc(freesasa.Structure(tmp)).totalArea()
    per = sum(chain_sasa(s, c.id) for c in chains)
    Path(tmp).unlink()
    return {
        "cif": str(cif),
        "chains": [c.id for c in chains],
        "residues": {c.id: len(list(c.get_residues())) for c in chains},
        "plddt_per_chain": per_chain_plddt,
        "interface_contacts_5A": len(contact_pairs),
        "clashes_2.2A": len(clash_pairs),
        "bsa_A2": round(per - total, 1),
    }


def main():
    rows = []
    cands = sorted(ROOT.glob("predictions/seed_*")) + [ROOT / "predictions/pilot"]
    for d in cands:
        cifs = sorted(d.rglob("*.cif"))
        if not cifs:
            continue
        cif = cifs[0]
        row = {"candidate": d.name, **screen_one(cif)}
        conf = {}
        for j in d.rglob("*summary_confidence*.json"):
            conf = json.load(open(j))
            break
        for k in ("plddt", "iptm", "ptm", "gpde"):
            row[k] = round(conf[k], 4) if isinstance(conf.get(k), float) else ""
        rows.append(row)
        print(row["candidate"], "pLDDT", row["plddt"], "ipTM", row["iptm"],
              "contacts", row["interface_contacts_5A"], "BSA", row["bsa_A2"],
              "clash", row["clashes_2.2A"])
    cols = ["candidate", "plddt", "iptm", "ptm", "gpde", "plddt_per_chain",
            "interface_contacts_5A", "bsa_A2", "clashes_2.2A", "chains", "residues", "cif"]
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    with open(out / "screening.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({**r, "plddt_per_chain": json.dumps(r["plddt_per_chain"]),
                        "chains": ",".join(r["chains"]),
                        "residues": json.dumps(r["residues"])})
    (out / "screening.json").write_text(json.dumps(rows, indent=1))
    print("saved", out / "screening.csv")


if __name__ == "__main__":
    main()
