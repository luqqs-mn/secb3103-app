import streamlit as st
from Bio import Entrez, SeqIO 
from Bio.SeqUtils.ProtParam import ProteinAnalysis
# you may put all your functions at HERE
def retrieve_data(uniprot_id):
    Entrez.email = "luqman-05@gmail.com"

    handle = Entrez.efetch(db="protein", id=uniprot_id, rettype = "fasta", retmode="text")

    record = SeqIO.read(handle, "fasta")
    handle.close()

    return record
    

def get_basic_analysis(sequence):
    """return length, amino acid counts, MW and pI"""
    analyser = ProteinAnalysis(str(sequence))

    return{
        "length": len(str(sequence)),
        "aa_count": analyser.count_amino_acids(), #amino acid count
        "mw" : analyser.molecular_weight(), #molecular weight (mw)
        "pI" : analyser.isoelectric_point() #isoelectric point (pI)
    }


# streamlit UI

st.title('Lab 1 - MUHAMMAD LUQMAN BIN MOHD AZMI')

protein_id = st.text_input('Enter Uniprot ID')
retrieve = st.button('Retrieve')

if retrieve:
    if protein_id!="":
                try:
                    #retrieve
                    record = retrieve_data(protein_id)
                    analysis = get_basic_analysis(record.seq)

                    #basic info display
                    st.subheader("Basic Info")
                    st.write("**ID:**", record.id)
                    st.write("**Description:**", record.description)
                    st.write("**Sequence**")
                    #display in seperate section
                    st.code(str(record.seq), language="text") 

                    #analysis
                    st.subheader("Analysis")
                    #display in same line, but diff column
                    col1, col2, col3 = st.columns(3)
                    col1.metric("Sequence Length", analysis["length"])
                    col2.metric("Molecular Weight (Da)", f"{analysis['mw']:.2f}")
                    col3.metric("Isoelectric Point (pI)", f"{analysis['pI']:.2f}")

                    #amino acid composition
                    st.subheader("Amino Acid Composition")
                    st.write(analysis["aa_count"])

                except Exception as e:
                    # error message
                    st.error(f"Could not retrieve ID '{protein_id}'. "
                            f"Please check the ID and try again.\n\nDetails: {e}")
    else:
        st.warning('Please enter Uniprot ID')




    
