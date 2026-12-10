def missing_residues(path):
    lst = []
    for line in open(path):
        if line.startswith('REMARK 465') and len(line.split()) == 5:
            # print(line.split())
            lst.append((line.split()[2], line.split()[3], line.split()[4]))
    print(lst)


missing_residues("1YCR.pdb")
