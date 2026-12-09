def needleman_wunsch(a, b, match=2, mismatch=-1, gap=-2):
    """Global pairwise alignment. Returns the two aligned strings."""
    n, m = len(a), len(b)
    prev = [j * gap for j in range(m + 1)]
    trace = [bytearray(m + 1) for _ in range(n + 1)]   # 0 diagonal, 1 up, 2 left
    for j in range(1, m + 1):
        trace[0][j] = 2
    for i in range(1, n + 1):
        cur = [i * gap] + [0] * m
        trace[i][0] = 1
        ai = a[i - 1]
        for j in range(1, m + 1):
            d = prev[j - 1] + (match if ai == b[j - 1] else mismatch)
            u = prev[j] + gap
            l = cur[j - 1] + gap
            if d >= u and d >= l:
                cur[j], trace[i][j] = d, 0
            elif u >= l:
                cur[j], trace[i][j] = u, 1
            else:
                cur[j], trace[i][j] = l, 2
        prev = cur

    # trace back from the bottom-right corner
    i, j = n, m
    ra, rb = [], []
    while i > 0 or j > 0:
        t = trace[i][j]
        if i > 0 and j > 0 and t == 0:
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and t == 1:
            ra.append(a[i - 1]); rb.append('-'); i -= 1
        else:
            ra.append('-'); rb.append(b[j - 1]); j -= 1
    return ''.join(reversed(ra)), ''.join(reversed(rb))


def _split_blocks(centre_aln, other_aln):
    """For one pairwise alignment:
    blocks[p] = letters of the other sequence in gap columns before centre residue p
    match[p]  = letter of the other sequence aligned to centre residue p"""
    blocks, match = [[]], []
    for c, o in zip(centre_aln, other_aln):
        if c == '-':
            blocks[-1].append(o)
        else:
            match.append(o)
            blocks.append([])
    return blocks, match


def build_msa(sequences):
    """Centre-star alignment. The FIRST sequence is the centre (put human first).
    Returns aligned sequences in the same order, all the same length."""
    if len(sequences) == 1:
        return list(sequences)
    centre = sequences[0]
    L = len(centre)

    parts = []
    for s in sequences[1:]:
        ca, oa = needleman_wunsch(centre, s)
        parts.append(_split_blocks(ca, oa))

    # "once a gap, always a gap": widest gap block at each centre position
    width = [max(len(blocks[p]) for blocks, _ in parts) for p in range(L + 1)]

    centre_row = []
    for p in range(L + 1):
        centre_row.append('-' * width[p])
        if p < L:
            centre_row.append(centre[p])
    rows = [''.join(centre_row)]

    for blocks, match in parts:
        row = []
        for p in range(L + 1):
            ins = ''.join(blocks[p])
            row.append(ins + '-' * (width[p] - len(ins)))
            if p < L:
                row.append(match[p])
        rows.append(''.join(row))
    return rows


if __name__ == "__main__":
    from conservation import sp_score, conservation_score

    seqs = ["MKTAYIAK", "MKTAYAK", "MKSAYIAK"]
    msa = build_msa(seqs)
    for row in msa:
        print(row)

    print("same length:", len({len(r) for r in msa}) == 1)
    print("no letters lost:", all(r.replace('-', '') == s for r, s in zip(msa, seqs)))
    print("SP score:", sp_score(msa))
    print("conservation:", conservation_score(msa))