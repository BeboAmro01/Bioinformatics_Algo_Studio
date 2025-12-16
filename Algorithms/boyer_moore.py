# --- Boyer-Moore Logic ---
def get_bad_char_table(pattern):
    table = {}
    for i in range(len(pattern) - 1):
        table[pattern[i]] = len(pattern) - 1 - i
    return table

def get_good_suffix_table(pattern):
    """
    Simplified construction of Good Suffix table.
    """
    m = len(pattern)
    table = [0] * (m + 1)
    # Case 1: Matching suffix occurs elsewhere
    # (Implementation omitted for brevity in simplified app, 
    # but basic shift logic is required for full BM)
    # This is a placeholder for the complex preprocessing 
    # required for the full Good Suffix rule.
    return [m] * (m + 1) # Default to full shift if not implemented deeply

def boyer_moore_search(text, pattern):
    """
    Implements Boyer-Moore with Bad Character Heuristic.
    """
    bad_char_table = get_bad_char_table(pattern)
    m = len(pattern)
    n = len(text)
    occurrences = []
    
    if m > n: return []

    skip = 0
    while skip <= n - m:
        j = m - 1
        while j >= 0 and pattern[j] == text[skip + j]:
            j -= 1
        if j < 0:
            occurrences.append(skip)
            skip += 1 # Simple shift after match
        else:
            # Bad Character Rule
            bc_shift = j - bad_char_table.get(text[skip+j], -1)
            skip += max(1, bc_shift)
    
    return occurrences