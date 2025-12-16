# --- Overlap Graph ---

def get_overlap(a, b, min_len=3):
    """Returns length of longest suffix of a that is prefix of b."""
    start = 0
    while True:
        start = a.find(b[:min_len], start)
        if start == -1:
            return 0
        if b.startswith(a[start:]):
            return len(a) - start
        start += 1

def overlap_graph(reads, min_len=3):
    """
    Creates an adjacency list for the overlap graph.
    reads: dictionary of {name: sequence}
    """
    adj_list = []
    names = list(reads.keys())
    for i in range(len(names)):
        for j in range(len(names)):
            if i != j:
                a_name, b_name = names[i], names[j]
                a_seq, b_seq = reads[a_name], reads[b_name]
                ov_len = get_overlap(a_seq, b_seq, min_len)
                if ov_len > 0:
                    adj_list.append((a_name, b_name, ov_len))
    return adj_list