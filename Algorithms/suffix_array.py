# # --- Suffix Array ---

def get_suffix_array(text):
    """
    Constructs the Suffix Array (SA).
    SA[i] is the starting index of the i-th lexicographically smallest suffix.
    """
    suffixes = [(text[i:], i) for i in range(len(text))]
    suffixes.sort()
    return [idx for suffix, idx in suffixes]

def get_inverse_suffix_array(suffix_arr):
    """
    Constructs the Inverse Suffix Array (ISA).
    ISA[i] tells you where the suffix starting at i is located in the SA.
    """
    n = len(suffix_arr)
    inverse_sa = [0] * n
    for rank, idx in enumerate(suffix_arr):
        inverse_sa[idx] = rank
    return inverse_sa

def get_lcp_array(text, suffix_arr, inverse_suffix_arr):
    """
    Constructs the Longest Common Prefix (LCP) Array using Kasai's Algorithm.
    LCP[i] is the length of the longest common prefix between 
    suffix SA[i] and suffix SA[i-1].
    """
    n = len(suffix_arr)
    lcp = [0] * n
    length = 0
    
    # Iterate through all suffixes in the order they appear in the text
    for i in range(n):
        # Get the rank of the current suffix
        rank = inverse_suffix_arr[i]
        
        # If it's the very first suffix in sorted order, LCP is 0
        if rank == 0:
            length = 0
            continue
        
        # Get the neighbor suffix (the one immediately before it in sorted order)
        j = suffix_arr[rank - 1]
        
        # Calculate match length
        while (i + length < n) and (j + length < n) and (text[i + length] == text[j + length]):
            length += 1
            
        lcp[rank] = length
        
        # Decrease length for the next iteration (Kasai's optimization)
        if length > 0:
            length -= 1
            
    return lcp

def find_longest_repeated_substring(text, suffix_arr, lcp_arr):
    """
    Finds the longest repeated substring in the text using the LCP array.
    """
    max_len = 0
    index = 0
    
    # The max value in the LCP array corresponds to the longest repeat
    for i in range(1, len(lcp_arr)):
        if lcp_arr[i] > max_len:
            max_len = lcp_arr[i]
            # The substring starts at suffix_arr[i]
            index = suffix_arr[i]
            
    if max_len > 0:
        return text[index : index + max_len], max_len
    return "", 0