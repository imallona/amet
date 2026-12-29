//! Within-cell mutual information at lag k: I_k = H(X_i) + H(X_{i+k}) - H(X_i, X_{i+k}).
//! The bias under independence, 1 / (2 N ln 2) bits for N pairs, is subtracted; no clamp at zero.

use super::shannon_entropy;
use crate::kmer::PairCounts;

/// Row sums count X_i, column sums count X_{i+k}.
fn marginals_from_pairs(pairs: &PairCounts) -> ([u32; 2], [u32; 2]) {
    let c = pairs.counts;
    let xi = [c[0] + c[1], c[2] + c[3]];
    let xj = [c[0] + c[2], c[1] + c[3]];
    (xi, xj)
}

/// Expected plug-in I_k of independent pairs: 1 / (2 N ln 2) bits.
pub fn independence_bias(n_pairs: u32) -> f64 {
    if n_pairs == 0 {
        return 0.0;
    }
    1.0 / (2.0 * n_pairs as f64 * std::f64::consts::LN_2)
}

/// Plug-in I_k minus the independence bias; can be negative, 0 without pairs.
pub fn i_k(pairs: &PairCounts) -> f64 {
    if pairs.total() == 0 {
        return 0.0;
    }
    i_k_uncorrected(pairs) - independence_bias(pairs.total())
}

pub fn i_k_uncorrected(pairs: &PairCounts) -> f64 {
    if pairs.total() == 0 {
        return 0.0;
    }
    let (xi, xj) = marginals_from_pairs(pairs);
    let h_xi = shannon_entropy(&xi);
    let h_xj = shannon_entropy(&xj);
    let h_joint = shannon_entropy(&pairs.counts);
    let i = h_xi + h_xj - h_joint;
    if i < 0.0 { 0.0 } else { i }
}

pub fn i_total_uncorrected(per_lag_pairs: &[PairCounts]) -> f64 {
    per_lag_pairs.iter().map(i_k_uncorrected).sum()
}

/// Sum of I_k over lags, one pair table per lag.
pub fn i_total(per_lag_pairs: &[PairCounts]) -> f64 {
    per_lag_pairs.iter().map(i_k).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pc(c00: u32, c01: u32, c10: u32, c11: u32) -> PairCounts {
        PairCounts {
            counts: [c00, c01, c10, c11],
        }
    }

    #[test]
    fn iid_uniform_balanced_gives_zero() {
        // H(X_i) = H(X_j) = 1, H(joint) = 2, I = 0.
        let pairs = pc(25, 25, 25, 25);
        assert!(i_k_uncorrected(&pairs).abs() < 1e-12);
    }

    #[test]
    fn iid_skewed_gives_zero() {
        // Independent at p = 0.1.
        let pairs = pc(81, 9, 9, 1);
        assert!(i_k_uncorrected(&pairs).abs() < 1e-12);
    }

    #[test]
    fn perfect_dependence_gives_full_marginal_entropy() {
        // X_i = X_j: I = H(X_i) = 1 bit at p = 0.5.
        let pairs = pc(50, 0, 0, 50);
        assert!((i_k_uncorrected(&pairs) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn perfect_anti_dependence_also_full() {
        // X_j = 1 - X_i: I = H(X_i) = 1 bit.
        let pairs = pc(0, 50, 50, 0);
        assert!((i_k_uncorrected(&pairs) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn empty_pairs_gives_zero() {
        let pairs = pc(0, 0, 0, 0);
        assert_eq!(i_k_uncorrected(&pairs), 0.0);
    }

    #[test]
    fn manuscript_example_010101() {
        // Sequence "010101", lag-1 pairs: {01:3, 10:2}.
        let pairs = pc(0, 3, 2, 0);
        let i = i_k_uncorrected(&pairs);
        assert!(i > 0.9, "expected high MI, got {}", i);
    }

    #[test]
    fn manuscript_example_011010_lower_than_010101() {
        // Sequence "011010", lag-1 pairs: {01:2, 10:2, 11:1}.
        let s1 = i_k_uncorrected(&pc(0, 3, 2, 0));
        let s2 = i_k_uncorrected(&pc(0, 2, 2, 1));
        assert!(
            s1 > s2,
            "010101 should have higher MI than 011010 (got {} vs {})",
            s1,
            s2
        );
    }

    #[test]
    fn period3_has_zero_lag1_nonzero_lag3() {
        // 010010010, lag-1 pairs: {00:2, 01:3, 10:3}.
        let pairs1 = pc(2, 3, 3, 0);
        let i1 = i_k_uncorrected(&pairs1);
        // lag-3 pairs: {00:4, 11:2}.
        let pairs3 = pc(4, 0, 0, 2);
        let i3 = i_k_uncorrected(&pairs3);
        assert!(
            i3 > i1,
            "lag-3 MI should exceed lag-1 MI for period-3 (got {} vs {})",
            i3,
            i1
        );
    }

    #[test]
    fn i_total_sums_per_lag() {
        let p1 = pc(50, 0, 0, 50);
        let p2 = pc(50, 0, 0, 50);
        let total = i_total_uncorrected(&[p1, p2]);
        assert!((total - 2.0).abs() < 1e-10);
    }

    #[test]
    fn corrected_subtracts_independence_bias() {
        // N = 100 pairs: bias = 1 / (200 ln 2) ~ 0.00721 bits.
        let pairs = pc(25, 25, 25, 25);
        assert!((i_k(&pairs) + 0.0072135).abs() < 1e-6);
        let dependent = pc(50, 0, 0, 50);
        assert!((i_k(&dependent) - (1.0 - 0.0072135)).abs() < 1e-6);
    }

    #[test]
    fn corrected_never_exceeds_plug_in() {
        for pairs in [
            pc(3, 0, 0, 2),
            pc(0, 3, 2, 0),
            pc(4, 1, 1, 0),
            pc(81, 9, 9, 1),
        ] {
            assert!(i_k(&pairs) < i_k_uncorrected(&pairs));
        }
    }

    #[test]
    fn corrected_empty_pairs_gives_zero() {
        assert_eq!(i_k(&pc(0, 0, 0, 0)), 0.0);
    }
}
