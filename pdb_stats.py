import numpy as np


def parse_pdb(path):
    ca_by_chain = {}
    residues_by_chain = {}
    het = 0

    for line in open(path):
        if line.startswith('ATOM'):
            chain = line[21]
            key = (line[21], line[22:26], line[26])
            residues_by_chain.setdefault(chain, set()).add(key)

            if line[12:16].strip() == 'CA':
                crood = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                ca_by_chain.setdefault(chain, []).append(crood)

        elif line.startswith('HETATM'):
            het += 1

    ca_by_chain = {c: np.array(v) for c, v in ca_by_chain.items()}
    return ca_by_chain, residues_by_chain, het


def intra_chain_contacts(croods, cutoff=8.0):
    d = np.linalg.norm(croods[:, None, :] - croods[None, :, :], axis=-1)
    n = len(croods)
    return ((d < cutoff).sum() - n) / 2


def inter_chain_contacts(croods_a, croods_b, cutoff=8.0):
    d = np.linalg.norm(croods_a[:, None, :] - croods_b[None, :, :], axis=-1)
    return int((d < cutoff).sum())


ca_by_chain, residues_by_chain, n_het = parse_pdb("1YCR.pdb")
print("HETATM行数：", n_het)
for chain in sorted(ca_by_chain):
    print(f"链{chain}8埃范围内相互作用CA数为：", intra_chain_contacts(ca_by_chain[chain]))

chains = sorted(ca_by_chain)
for i in range(len(chains)):
    for j in range(i + 1, len(chains)):
        a, b = chains[i], chains[j]
        print(f"链{a}-{b}间，8埃内接触CA对数为：", inter_chain_contacts(ca_by_chain[a], ca_by_chain[b]))
