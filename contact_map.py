import argparse
import numpy as np


def parse_ca(path, chain=None):
    croods, keys, seen = [], [], set()
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM"):
            continue
        if line[16] not in [" ", "A"]:
            continue
        if line[12:16].strip() != "CA":
            continue
        ch = line[21]
        if chain and chain != ch:
            continue
        key = (ch, int(line[22:26]), line[26].strip(), line[17:20].strip())
        if key in seen:
            continue
        seen.add(key)
        keys.append(key)
        croods.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])

    return np.asarray(croods, dtype=float), keys


def contacts_map(croods, cutoff=8.0):
    d = np.linalg.norm(croods[:, None, :] - croods[None, :, :], axis=-1)
    cm = d < cutoff
    np.fill_diagonal(cm, False)  # 对角线元素设置为false
    return cm, d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdb")
    ap.add_argument("--chain", default=None)
    ap.add_argument("--cutoff", type=float, default=8.0)
    ap.add_argument("--out", default="contacts_map.csv")
    args = ap.parse_args()

    croods, keys = parse_ca(args.pdb, args.chain)
    if len(croods) < 2:
        raise SystemExit("CA太少：检查--chain或pdb文件")

    cm, dist = contacts_map(croods, args.cutoff)

    np.savetxt(args.out, cm.astype(int), fmt="%d", delimiter=",")

    res_out = args.out.rsplit(".", 1)[0] + "_residues.csv"
    with open(res_out, "w", encoding="utf-8") as f:
        f.write("index,chain,resseq,icode,resname\n")
        for i, (ch, resseq, icode, resname) in enumerate(keys):
            f.write(f"{i},{ch},{resseq},{icode},{resname}\n")

    pairs = np.argwhere(np.triu(cm, 1))
    print(f"residues:{len(keys)}")
    print(f"shape:{cm.shape}, symmetric:{np.array_equal(cm, cm.T)}")
    print(f"contacts pairs:{len(pairs)}")
    for i, j in pairs:
        a, b = keys[i], keys[j]
        print(f"{a[0]}{a[1]}{a[2]}({a[3]})--{b[0]}{b[1]}{b[2]}({b[3]})"
              f"distance={dist[i, j]:.2f}")
    print("saved:", args.out, "and", res_out)


if __name__ == "__main__":
    main()
