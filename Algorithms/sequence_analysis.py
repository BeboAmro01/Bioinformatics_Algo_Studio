def parse_fasta(uploaded_file):
    """Parses a FASTA file uploaded via Streamlit."""
    sequences = {}
    if uploaded_file is not None:
        content = uploaded_file.getvalue().decode("utf-8")
        lines = content.splitlines()
        header = None
        seq = []
        for line in lines:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if header:
                    sequences[header] = "".join(seq)
                header = line[1:] # Remove '>'
                seq = []
            else:
                seq.append(line)
        if header:
            sequences[header] = "".join(seq)
    return sequences

def calculate_gc(dna_seq):
    if not dna_seq: return 0
    g = dna_seq.count('G')
    c = dna_seq.count('C')
    return (g + c) / len(dna_seq) * 100

def dna_operations(dna_seq):
    complement_map = str.maketrans("ACGTacgt", "TGCAtgca")
    complement = dna_seq.translate(complement_map)
    reverse = dna_seq[::-1]
    reverse_complement = complement[::-1]
    return reverse, complement, reverse_complement

def translate_dna(dna_seq):
    """Translates DNA to Amino Acids (Standard Code)."""
    codon_table = {
        'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
        'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
        'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
        'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
        'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
        'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
        'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
        'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
        'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
        'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
        'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
        'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
        'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
        'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
        'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_',
        'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
    }
    protein = ""
    if len(dna_seq) % 3 == 0:
        for i in range(0, len(dna_seq), 3):
            codon = dna_seq[i:i+3].upper()
            protein += codon_table.get(codon, 'X')
    return protein
