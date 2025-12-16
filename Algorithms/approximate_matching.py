# --- Approximate Matching ---
import numpy as np

def hamming_distance(s1, s2):
    """Calculates the Hamming distance between two strings of equal length."""
    if len(s1) != len(s2):
        return "Error: Strings must be equal length"
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))

def edit_distance_dp(s1, s2):
    """Calculates the Edit Distance using Dynamic Programming."""
    m, n = len(s1), len(s2)
    # Initialize matrix of zeros
    dp = np.zeros((m + 1, n + 1), dtype=int)

    # Initialize first row and column
    for i in range(m + 1): dp[i][0] = i
    for j in range(n + 1): dp[0][j] = j

    # Fill DP table
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            cost = 0 if s1[i - 1] == s2[j - 1] else 1
            dp[i][j] = min(dp[i - 1][j] + 1,      # Deletion
                           dp[i][j - 1] + 1,      # Insertion
                           dp[i - 1][j - 1] + cost) # Substitution
    
    return dp[m][n], dp