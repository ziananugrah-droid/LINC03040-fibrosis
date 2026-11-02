"""Median-ratio normalization following the historical analysis convention."""
import numpy as np

def median_ratio_size_factors(counts):
    counts=np.asarray(counts, dtype=float)
    if counts.ndim!=2 or not np.isfinite(counts).all() or (counts<0).any():
        raise ValueError('Expected finite nonnegative genes-by-samples matrix')
    eligible=np.all(counts>0,axis=1)
    if not eligible.any(): raise ValueError('No genes positive in all staged analytical samples')
    log_ref=np.log(counts[eligible]).mean(axis=1)
    ratios=counts[eligible]/np.exp(log_ref)[:,None]
    factors=np.median(ratios,axis=0)
    if not np.isfinite(factors).all() or (factors<=0).any():
        raise ValueError('Invalid size factors')
    return factors,int(eligible.sum())

def normalize_target(counts,target):
    factors,n_eligible=median_ratio_size_factors(counts)
    return np.asarray(target,dtype=float)/factors, factors, n_eligible
