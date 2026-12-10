import argparse

import numpy as np


def parse_residues(path):
    residues = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM"):
                continue
            if line[16] not in [" ", "A"]:
                continue
            name = line[12:16].strip()
            element = line[76:78].strip().upper()
            if element == "H" or (not element and name.startswith("H")):
                continue
            key = (line[21], line[22:26].strip(), line[26].strip())
            if key not in residues:
                residues[key] = {"name": line[17:20].strip(), "xyz": []}
            residues[key]["xyz"].append((float(line[30:38]),
                                        float(line[38:46]),
                                        float(line[46:54])))
    return residues


def min_distance(xyz_a, xyz_b):
    a = np.asarray(xyz_a, dtype=float)
    b = np.asarray(xyz_b, dtype=float)
    return float(np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdb")
    ap.add_argument("--chain-a", default=None)
    ap.add_argument("--chain-b", default=None)
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--out", default="interface.csv")
    args = ap.parse_args()

    residues = parse_residues(args.pdb)
    chains = sorted({k[0] for k in residues})
    if len(chains) < 2:
        raise SystemExit(f"只找到链{chains}，界面脚本需要多链复合物")

    chain_a = args.chain_a or chains[0]
    chain_b = args.chain_b or chains[1]
    if chain_a == chain_b:
        raise SystemExit("两条链不能相同")

    a_res = {k: v for k, v in residues.items() if k[0] == chain_a}
    b_res = {k: v for k, v in residues.items() if k[0] == chain_b}

    rows = []
    for ka, va in a_res.items():
        for kb, vb in b_res.items():
            d = min_distance(va["xyz"], vb["xyz"])
            if d < args.cutoff:
                rows.append((ka[0], ka[1], va["name"],
                             kb[0], kb[1], vb["name"], d))

    rows.sort(key=lambda r: r[-1])

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("chain_a,res_a,resname_a,chain_b,res_b,resname_b,min_dist\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]},{r[6]:.2f}\n")

    uniq_a = sorted({(r[0], r[1], r[2]) for r in rows}, key=lambda x: int(x[1]))
    uniq_b = sorted({(r[3], r[4], r[5]) for r in rows}, key=lambda x: int(x[1]))
    print(f"chains:{chain_a} x {chain_b}, cutoff:{args.cutoff}A")
    print(f"pairs:{len(rows)}")
    print(f"{chain_a} interface residues:{len(uniq_a)}:")
    print(" ".join(f"{a}{b}{c}" for c, b, a in uniq_a))
    print(f"{chain_b} interface residues:{len(uniq_b)}")
    print(" ".join(f"{a}{b}{c}" for c, b, a in uniq_b))
    print("saved:", args.out)


if __name__ == "__main__":
    main()
