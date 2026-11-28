#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从仓库 results/ 生成报告的两张 Markdown 表。"""
import csv
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"


def read_csv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return {r["candidate"]: r for r in csv.DictReader(f)}


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def main():
    scoring = read_csv(RESULTS / "scoring_free.csv")
    md = {k.split("_", 2)[2]: v for k, v in read_csv(RESULTS / "md_analysis.csv").items()}
    nv = read_csv(RESULTS / "native_validation.csv")
    rosetta = read_csv(RESULTS / "rosetta_scoring.csv")

    top3 = list(scoring.keys())[:3]

    print("## 表 A：预测与物理合理性（全部 6 候选）\n")
    hdr = ["Candidate", "pLDDT", "ipTM", "H3 pLDDT", "Contacts(5Å)", "BSA(Å²)",
           "PRODIGY ΔG", "PRODIGY Kd", "Rosetta dG 前→后(REU)",
           "MD RMSD-bb 末(nm)", "MD VHH位姿 末(nm)", "MD H3 末(nm)", "MD Rg 均值(nm)",
           "链间氢键均值", "MD 温度均值(K)"]
    rows = []
    for c, r in scoring.items():
        m = md.get(c, {})
        ros = rosetta[c]
        before = float(ros["Rosetta_dG_before"])
        after = float(ros["Rosetta_dG_after"])
        rows.append([c, r.get("plddt", ""), r.get("iptm", ""), r.get("h3_plddt", ""),
                     r.get("interface_contacts_5A", ""), r.get("bsa_A2", ""),
                     r.get("prodigy_dG", ""), r.get("prodigy_Kd", ""),
                     f"{before:.1f}→{after:.1f}",
                     m.get("rmsd_backbone_nm_last", ""),
                     m.get("rmsd_vhh_agfit_nm_last", ""),
                     m.get("rmsd_h3_nm_last", ""),
                     m.get("gyrate_nm_mean", ""),
                     m.get("hbond_inter_mean", ""),
                     m.get("14_mean", "")])
    print(md_table(hdr, rows))
    print("\n（MD 列仅 Top3 完成 10ns；RMSD/Rg 已做 PBC 修正 trjconv -pbc mol -center）")

    print("\n## 表 B：Native validation（对照 1OP9 实验结构）\n")
    hdr2 = ["Candidate", "DockQ", "iRMSD(Å)", "LRMSD(Å)", "H3 RMSD(Å)", "fnat(接触恢复)",
            "Fnonnat", "抗原叠合RMSD(Å)", "BSA差(Å²)"]
    rows2 = []
    order = [c for c in top3 if c in nv] + [c for c in nv if c not in top3]
    for c in order:
        v = nv[c]
        rows2.append([c, v.get("dockq", ""), v.get("irmsd", ""), v.get("lrmsd", ""),
                      v.get("h3_rmsd_A", ""), v.get("fnat", ""), v.get("fnonnat", ""),
                      v.get("ag_fit_rmsd_A", ""), v.get("bsa_diff_A2", "")])
    print(md_table(hdr2, rows2))


if __name__ == "__main__":
    main()
