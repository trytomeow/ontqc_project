# Mean quality of one read
import math
import numpy as np

def mean_quality(record):
    # Change Q into an error probability: P = 10^(-Q/10)
    # Reason to change Q to P, e.g. (Q10 + Q20)/2 != Q15
    p_errors = [10 ** (-q / 10) for q in record.letter_annotations["phred_quality"]]

    # If empty read
    if len(p_errors) == 0:
        return 0
    
    # Average the p_errors, then change back into Q
    return -10 * math.log10(sum(p_errors) / len(p_errors))

def calculate_quality_stats(record):
    qualities = np.array(
        record.letter_annotations["phred_quality"]
    )

    error_probs = 10 ** (-qualities / 10.0)
    
    return error_probs.sum()
    # return qualities.mean(), error_probs.sum()
