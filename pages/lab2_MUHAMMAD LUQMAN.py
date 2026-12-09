import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis



# LAB 1 FUNCTIONS (unchanged)


def retrieve_data(uniprot_id):
    Entrez.email = "luqman-05@gmail.com"
    handle = Entrez.efetch(db="protein", id=uniprot_id,
                           rettype="fasta", retmode="text")
    record = SeqIO.read(handle, "fasta")
    handle.close()
    return record


def get_basic_analysis(sequence):
    analyser = ProteinAnalysis(str(sequence))
    return {
        "length": len(str(sequence)),
        "aa_count": analyser.count_amino_acids(),
        "mw": analyser.molecular_weight(),
        "pI": analyser.isoelectric_point(),
    }



# LAB 2 — PAIRWISE ALIGNMENT (no libraries used)


def build_matrix(seq1, seq2, match, mismatch, gap, mode="global"):
    """
    Build the scoring matrix and a parallel 'direction' matrix.

    direction[i][j] stores which cell we came from:
        'D' = diagonal (match / mismatch)
        'U' = up       (gap in seq2)
        'L' = left     (gap in seq1)
        None = starting cell (no parent)
    """
    n, m = len(seq1), len(seq2)

    # 1. Initialise matrix 
    score = [[0] * (m + 1) for _ in range(n + 1)]
    direction = [[None] * (m + 1) for _ in range(n + 1)]

    if mode == "global":
        # First row/col penalised by gap
        for i in range(1, n + 1):
            score[i][0] = score[i - 1][0] + gap
            direction[i][0] = 'U'
        for j in range(1, m + 1):
            score[0][j] = score[0][j - 1] + gap
            direction[0][j] = 'L'
    # For local, everything stays 0 

    # 2.Fill matrix 
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            # 3 candidate scores
            if seq1[i - 1] == seq2[j - 1]:
                diag = score[i - 1][j - 1] + match
            else:
                diag = score[i - 1][j - 1] + mismatch

            up = score[i - 1][j] + gap
            left = score[i][j - 1] + gap

            best = max(diag, up, left)

            if mode == "local":
                # Never go below 0
                if best < 0:
                    best = 0
                    direction[i][j] = None   # stop traceback 
                else:
                    # Record where the best came from
                    if best == diag:
                        direction[i][j] = 'D'
                    elif best == up:
                        direction[i][j] = 'U'
                    else:
                        direction[i][j] = 'L'
            else:  # global
                score[i][j] = best
                if best == diag:
                    direction[i][j] = 'D'
                elif best == up:
                    direction[i][j] = 'U'
                else:
                    direction[i][j] = 'L'

            score[i][j] = best

    return score, direction


def traceback(seq1, seq2, score, direction, mode="global"):
    """
    Walk backwards from the best cell and reconstruct the two aligned strings.
    Returns: (aligned1, aligned2, path, best_score)
    """
    n, m = len(seq1), len(seq2)

    if mode == "global":
        i, j = n, m
        best_score = score[n][m]
    else:  
        best_score = 0
        i, j = 0, 0
        for r in range(n + 1):
            for c in range(m + 1):
                if score[r][c] > best_score:
                    best_score = score[r][c]
                    i, j = r, c

    path = [(i, j)]          
    al1, al2 = [], []

    while True:
        d = direction[i][j]

        if d is None:        # reached start (global) or score==0 (local)
            break

        if d == 'D':
            al1.append(seq1[i - 1])
            al2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif d == 'U':
            al1.append(seq1[i - 1])
            al2.append('-')
            i -= 1
        else:  # 'L'
            al1.append('-')
            al2.append(seq2[j - 1])
            j -= 1

        path.append((i, j))

    #  built them backwards → reverse
    al1.reverse()
    al2.reverse()
    path.reverse()

    return "".join(al1), "".join(al2), path, best_score



# STREAMLIT UI


st.set_page_config(page_title="Lab  - Alignment", layout="wide")
st.title("Lab 2 - Pairwise Sequence Alignment")
st.caption("MUHAMMAD LUQMAN BIN MOHD AZMI")

# Sidebar navigation 
page = st.sidebar.radio("Choose a lab", ["Lab 1 — Protein Info", "Lab 2 — Alignment"])



# PAGE 1: LAB 1 (your original protein app)

if page == "Lab 1 — Protein Info":
    protein_id = st.text_input("Enter Uniprot ID")
    retrieve = st.button("Retrieve")

    if retrieve:
        if protein_id != "":
            try:
                record = retrieve_data(protein_id)
                analysis = get_basic_analysis(record.seq)

                st.subheader("Basic Info")
                st.write("**ID:**", record.id)
                st.write("**Description:**", record.description)
                st.write("**Sequence**")
                st.code(str(record.seq), language="text")

                st.subheader("Analysis")
                col1, col2, col3 = st.columns(3)
                col1.metric("Sequence Length", analysis["length"])
                col2.metric("Molecular Weight (Da)", f"{analysis['mw']:.2f}")
                col3.metric("Isoelectric Point (pI)", f"{analysis['pI']:.2f}")

                st.subheader("Amino Acid Composition")
                st.write(analysis["aa_count"])
            except Exception as e:
                st.error(f"Could not retrieve ID '{protein_id}'.\n\nDetails: {e}")
        else:
            st.warning("Please enter Uniprot ID")



# PAGE 2: LAB 2 (alignment)

else:
    st.subheader("Inputs")

    colA, colB = st.columns(2)
    seq1 = colA.text_input("Sequence 1")
    seq2 = colB.text_input("Sequence 2")

    st.subheader("Scoring & Mode")
    c1, c2, c3, c4 = st.columns(4)
    mode = c1.selectbox("Alignment mode", ["global", "local"])
    match_score = c2.number_input("Match score", value=1, step=1)
    mismatch_score = c3.number_input("Mismatch score", value=-1, step=1)
    gap_score = c4.number_input("Gap score", value=-2, step=1)

    run = st.button("Run alignment")

    if run:
        if seq1 == "" or seq2 == "":
            st.warning("Please enter both sequences.")
        else:
            # Uppercase to avoid case-sensitive surprises
            s1, s2 = seq1.upper(), seq2.upper()

            score, direction = build_matrix(
                s1, s2, match_score, mismatch_score, gap_score, mode=mode
            )
            aligned1, aligned2, path, best = traceback(
                s1, s2, score, direction, mode=mode
            )

            # score
            st.subheader("Alignment score")
            st.metric("Score", best)

            # Aligned sequences 
            st.subheader("Aligned sequences")
            st.code(f"Seq1: {aligned1}\n      {''.join('|' if a==b and a!='-' else ' ' for a,b in zip(aligned1, aligned2))}\nSeq2: {aligned2}", language="text")

            # Matrix with backtrace path 
            st.subheader("Score matrix")
            st.caption("⭐ = backtrace path cell,  |  shown as 'score' in each cell.")

            path_set = set(path)

           
            import pandas as pd

            
            header = ["", "-"] + [f"{ch}{j}" for j, ch in enumerate(s2, 1)]
            rows = []
            for i in range(len(s1) + 1):
                row = []
                # First column = '-' for row 0, else s1[i-1]
                row.append("-" if i == 0 else s1[i - 1])
                for j in range(len(s2) + 1):
                    val = score[i][j]
                    cell = f"{val}"
                    if (i, j) in path_set:
                        cell = f"⭐{val}"
                    row.append(cell)
                rows.append(row)

            df = pd.DataFrame(rows, columns=header)
            st.dataframe(df, use_container_width=True)

            st.caption("Traceback path (from start → end): " + " → ".join(f"({i},{j})" for i, j in path))