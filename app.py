import streamlit as st
import pandas as pd
import numpy as np

# --- IMPORT ALGORITHMS ---
# Ensure your Algorithms folder has all the files we fixed previously
from Algorithms.sequence_analysis import *
from Algorithms.boyer_moore import *
from Algorithms.suffix_array import *
from Algorithms.overlap_graph import *
from Algorithms.approximate_matching import *

# --- PAGE CONFIGURATION ---
st.set_page_config(
    page_title="Bioinformatics Studio",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# --- CUSTOM CSS ---
st.markdown("""
    <style>
    .main {
        background-color: #fcfcfc;
    }
    .stButton>button {
        width: 100%;
        border-radius: 5px;
        height: 3em;
    }
    div.stContainer {
        border: 1px solid #e6e6e6;
        padding: 20px;
        border-radius: 10px;
        box-shadow: 0 4px 6px rgba(0,0,0,0.05);
    }
    </style>
    """, unsafe_allow_html=True)

# --- SIDEBAR: NAVIGATION & DATA ---
st.sidebar.image("https://cdn-icons-png.flaticon.com/512/3022/3022646.png", width=80)
st.sidebar.title("Bio-Toolbox")
st.sidebar.markdown("---")

# Navigation
pages = {
    "Home": "🏠 Home",
    "Sequence Analysis": "🧬 Sequence Analysis",
    "Pattern Matching": "🔍 Pattern Matching",
    "Suffix Arrays": "🔠 Suffix Arrays",
    "Overlap Graph": "🕸️ Overlap Graph",
    "Approximate Matching": "⚖️ Approximate Matching"
}
selection = st.sidebar.radio("Go to", list(pages.keys()), format_func=lambda x: pages[x])

st.sidebar.markdown("---")
st.sidebar.subheader("📁 Data Input")

# Global File Uploader
uploaded_file = st.sidebar.file_uploader("Upload FASTA File", type=["fasta", "fa"])

# Load Sequences (Global)
sequences = {}
if uploaded_file:
    sequences = parse_fasta(uploaded_file)
    st.sidebar.success(f"Loaded {len(sequences)} sequences.")
    
    # Global Sequence Selector (for single-seq algorithms)
    selected_seq_name = st.sidebar.selectbox("Active Sequence", list(sequences.keys()))
    selected_seq = sequences[selected_seq_name]
else:
    st.sidebar.info("Upload a file or use manual input in the tools.")
    selected_seq = ""

# ==========================================
#  PAGE 1: HOME DASHBOARD
# ==========================================
if selection == "Home":
    st.title("👋 Welcome to Bioinformatics Studio")
    st.markdown("### Your all-in-one toolkit for DNA sequence analysis and algorithms.")
    st.divider()

    col1, col2, col3 = st.columns(3)

    with col1:
        st.markdown("#### 🧬 Sequence Analysis")
        st.caption("GC Content, Translation, Nucleotide Distribution")
        st.info("Best for: Basic DNA Stats")

    with col2:
        st.markdown("#### 🔍 Pattern Matching")
        st.caption("Boyer-Moore Algorithm, Bad Character Heuristic")
        st.info("Best for: Motif Finding")

    with col3:
        st.markdown("#### ⚖️ Approx Matching")
        st.caption("Hamming & Edit Distance with DP Matrix")
        st.info("Best for: Mutation Analysis")

    st.markdown("---")
    
    col4, col5 = st.columns([1, 1])
    with col4:
         st.markdown("#### 🕸️ Overlap Graphs")
         st.caption("Genome Assembly visualization using Graphviz")
    
    with col5:
         st.markdown("#### 🔠 Suffix Arrays")
         st.caption("Suffix Array & Inverse Suffix Array construction")

# ==========================================
#  PAGE 2: SEQUENCE ANALYSIS
# ==========================================
elif selection == "Sequence Analysis":
    st.title("🧬 Sequence Analysis Dashboard")
    
    # Fallback to manual input if no file
    if not selected_seq:
        selected_seq = st.text_area("Or enter DNA Sequence here:", height=150)
    
    if selected_seq:
        clean_seq = "".join(selected_seq.split()) 

        # --- Metrics ---
        st.subheader("General Statistics")
        gc = calculate_gc(clean_seq)
        col1, col2, col3 = st.columns(3)
        col1.metric("Length", f"{len(clean_seq)} bp")
        col2.metric("GC Content", f"{gc:.2f}%")
        col3.metric("AT Content", f"{100 - gc:.2f}%")

        st.divider()

        # --- Visualization Tabs ---
        tab1, tab2, tab3 = st.tabs(["📊 Composition", "🔄 Transforms", "🧪 Protein"])
        
        with tab1:
            st.markdown("**Nucleotide Distribution**")
            counts = {n: clean_seq.count(n) for n in ['A', 'T', 'G', 'C']}
            st.bar_chart(pd.DataFrame.from_dict(counts, orient='index', columns=['Count']))

        with tab2:
            rev, comp, rev_comp = dna_operations(clean_seq)
            c1, c2 = st.columns(2)
            c1.text_area("Complement", comp)
            c2.text_area("Reverse Complement", rev_comp)

        with tab3:
            protein = translate_dna(clean_seq)
            st.success("Translation Complete")
            st.code(protein, language="text")

# ==========================================
#  PAGE 3: PATTERN MATCHING
# ==========================================
elif selection == "Pattern Matching":
    st.title("🔍 Boyer-Moore Search")
    
    if not selected_seq:
        selected_seq = st.text_area("Enter Text (DNA) to search in:")
        
    pattern = st.text_input("Enter Pattern to search for:")
    
    if st.button("Search Pattern") and pattern and selected_seq:
        matches = boyer_moore_search(selected_seq, pattern)
        
        if matches:
            st.success(f"Pattern found {len(matches)} times!")
            st.write(f"Indices: {matches}")
        else:
            st.warning("Pattern not found.")
            
        with st.expander("View Bad Character Table"):
            st.json(get_bad_char_table(pattern))

# ==========================================
#  PAGE 4: SUFFIX ARRAYS (ADVANCED)
# ==========================================
elif selection == "Suffix Arrays":
    st.title("🔠 Advanced Suffix & LCP Arrays")
    st.markdown("Analyze sequence complexity and find repeated patterns.")
    
    # Input
    inp_seq = selected_seq if selected_seq else st.text_input("Enter string (e.g., BANANA):", "BANANA")
    
    if inp_seq:
        # Add terminator used for SA construction logic typically
        # Note: Kasai's algo works best if we consider the string raw or handle the terminator carefully.
        # For this demo, we will use the string as-is for LCP accuracy on repeats.
        
        st.subheader("1. Structure Construction")
        sa = get_suffix_array(inp_seq)
        inv_sa = get_inverse_suffix_array(sa)
        lcp = get_lcp_array(inp_seq, sa, inv_sa)
        
        # Create a DataFrame for clear viewing
        df_sa = pd.DataFrame({
            "Index (i)": range(len(inp_seq)),
            "Suffix Array (SA)": sa,
            "LCP Value": lcp,
            "Suffix": [inp_seq[i:] for i in sa]
        })
        
        st.dataframe(df_sa, use_container_width=True)
        
        st.divider()
        
        st.subheader("2. Biological Insights")
        
        # Find Longest Repeated Substring
        lrs, lrs_len = find_longest_repeated_substring(inp_seq, sa, lcp)
        
        col1, col2 = st.columns(2)
        
        with col1:
            st.info("Longest Repeated Substring")
            if lrs_len > 0:
                st.metric("Length", lrs_len)
                st.code(lrs, language="text")
                st.caption(f"This sequence appears at least twice in your text.")
            else:
                st.write("No repeats found.")
        
        with col2:
            st.info("LCP Distribution")
            st.line_chart(lcp)
            st.caption("Peaks in this chart indicate highly repetitive regions.")

            
# ==========================================
#  PAGE 5: OVERLAP GRAPH
# ==========================================
elif selection == "Overlap Graph":
    st.title("🕸️ Overlap Graph Visualization")
    
    st.info("This algorithm requires multiple sequences (reads). Upload a FASTA file with >2 reads.")
    min_overlap = st.slider("Minimum Overlap Length", 3, 20, 3)
    
    if len(sequences) < 2:
        st.warning("⚠️ Please upload a FASTA file with at least 2 sequences to generate a graph.")
    else:
        if st.button("Generate Assembly Graph"):
            adj_list = overlap_graph(sequences, min_len=min_overlap)
            
            st.write(f"**Found {len(adj_list)} overlaps** (Min Length: {min_overlap})")
            
            # Tabular Data
            df_overlaps = pd.DataFrame(adj_list, columns=["From Node", "To Node", "Overlap Length"])
            st.dataframe(df_overlaps, use_container_width=True)
            
            # Visual Graph
            if adj_list:
                st.markdown("### Graph Visualization")
                dot_code = 'digraph G {\n'
                dot_code += '  rankdir=LR;\n'
                dot_code += '  node [style=filled, fillcolor="#E8F5E9", shape=box];\n'
                for a, b, w in adj_list:
                    dot_code += f'  "{a}" -> "{b}" [label="{w}"];\n'
                dot_code += '}'
                st.graphviz_chart(dot_code)

# ==========================================
#  PAGE 6: APPROXIMATE MATCHING
# ==========================================
elif selection == "Approximate Matching":
    st.title("⚖️ Approximate Matching")
    
    col1, col2 = st.columns(2)
    s1 = col1.text_input("Pattern (P)", "GCGT")
    s2 = col2.text_input("Text (T)", "GCTT")
    
    tab1, tab2 = st.tabs(["Hamming Distance", "Edit Distance (DP)"])
    
    with tab1:
        if len(s1) == len(s2):
            st.metric("Hamming Distance", hamming_distance(s1, s2))
        else:
            st.error("Hamming distance requires strings of equal length.")
            
    with tab2:
        if st.button("Run Dynamic Programming"):
            dist, matrix = edit_distance_dp(s1, s2)
            st.metric("Minimum Edit Distance", dist)
            
            st.write("dp matrix:")
            df_dp = pd.DataFrame(matrix)
            
            # --- FIX: Rename duplicate columns to avoid Streamlit Error ---
            if len(s1) < 20 and len(s2) < 20:
                cols_raw = ["-"] + list(s2)
                # Adds a number to each letter (G_1, C_2, T_3, T_4) so they are unique
                df_dp.columns = [f"{char}_{i}" for i, char in enumerate(cols_raw)]
                
                rows_raw = ["-"] + list(s1)
                df_dp.index = [f"{char}_{i}" for i, char in enumerate(rows_raw)]
            
            st.dataframe(df_dp)