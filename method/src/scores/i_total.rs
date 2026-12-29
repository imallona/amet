//! Within-cell mutual information at lag k: I_k = H(X_i) + H(X_{i+k}) - H(X_i, X_{i+k}).
//! Its expectation under independence, given the margins of the pair table, is subtracted; no clamp at zero.

use super::shannon_entropy;
use crate::kmer::PairCounts;

/// Row sums count X_i, column sums count X_{i+k}.
fn marginals_from_pairs(pairs: &PairCounts) -> ([u32; 2], [u32; 2]) {
    let c = pairs.counts;
    let xi = [c[0] + c[1], c[2] + c[3]];
    let xj = [c[0] + c[2], c[1] + c[3]];
    (xi, xj)
}

/// Hypergeometric terms below this fraction of the modal term are dropped.
const NEGLIGIBLE_WEIGHT: f64 = 1e-12;

/// Expected plug-in I_k of independent pairs with these margins, in bits.
/// The count of 11 pairs is hypergeometric given the margins; the sum runs outwards from its mode.
pub fn independence_bias(pairs: &PairCounts) -> f64 {
    let (xi, xj) = marginals_from_pairs(pairs);
    let n = pairs.total() as i64;
    let (ones_i, ones_j) = (xi[1] as i64, xj[1] as i64);
    let lowest = (ones_i + ones_j - n).max(0);
    let highest = ones_i.min(ones_j);
    if n == 0 || lowest == highest {
        return 0.0;
    }
    let table = |both: i64| -> [u32; 4] {
        [
            (n - ones_i - ones_j + both) as u32,
            (ones_j - both) as u32,
            (ones_i - both) as u32,
            both as u32,
        ]
    };
    // P(both + 1) / P(both)
    let step_up = |both: i64| -> f64 {
        ((ones_i - both) * (ones_j - both)) as f64
            / ((both + 1) * (n - ones_i - ones_j + both + 1)) as f64
    };
    let mode = (((ones_i + 1) * (ones_j + 1)) / (n + 2)).clamp(lowest, highest);
    let mut weight_sum = 1.0;
    let mut joint_entropy_sum = shannon_entropy(&table(mode));
    let mut weight = 1.0;
    for both in mode..highest {
        weight *= step_up(both);
        if weight < NEGLIGIBLE_WEIGHT {
            break;
        }
        weight_sum += weight;
        joint_entropy_sum += weight * shannon_entropy(&table(both + 1));
    }
    weight = 1.0;
    for both in (lowest..mode).rev() {
        weight /= step_up(both);
        if weight < NEGLIGIBLE_WEIGHT {
            break;
        }
        weight_sum += weight;
        joint_entropy_sum += weight * shannon_entropy(&table(both));
    }
    shannon_entropy(&xi) + shannon_entropy(&xj) - joint_entropy_sum / weight_sum
}

/// Plug-in I_k minus the independence bias; can be negative, 0 without pairs.
pub fn i_k(pairs: &PairCounts) -> f64 {
    if pairs.total() == 0 {
        return 0.0;
    }
    i_k_uncorrected(pairs) - independence_bias(pairs)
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
    fn bias_of_a_two_by_two_table_with_two_ones_each() {
        // 11 count is 0, 1, 2 with probability 1/6, 4/6, 1/6; I is 1, 0, 1 bit.
        let pairs = pc(1, 1, 1, 1);
        assert!((independence_bias(&pairs) - 1.0 / 3.0).abs() < 1e-12);
        assert!((i_k(&pairs) + 1.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn bias_approaches_first_order_term() {
        let pairs = pc(250, 250, 250, 250);
        let first_order = 1.0 / (2.0 * 1000.0 * std::f64::consts::LN_2);
        assert!((independence_bias(&pairs) / first_order - 1.0).abs() < 0.01);
    }

    #[test]
    fn bias_is_zero_without_both_states() {
        assert_eq!(independence_bias(&pc(20, 0, 0, 0)), 0.0);
        assert_eq!(i_k(&pc(0, 0, 0, 20)), 0.0);
    }

    #[test]
    fn bias_is_smaller_than_first_order_at_low_methylation() {
        let pairs = pc(26, 1, 1, 0);
        let first_order = 1.0 / (2.0 * 28.0 * std::f64::consts::LN_2);
        let bias = independence_bias(&pairs);
        assert!(bias > 0.0 && bias < first_order / 2.0);
    }

    #[test]
    fn bias_matches_full_enumeration() {
        fn choose(n: u32, k: u32) -> f64 {
            (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
        }
        let pairs = pc(30, 9, 7, 6);
        let (n, ones_i, ones_j) = (52u32, 13u32, 15u32);
        let mut expected = 0.0;
        for both in 0..=13u32 {
            let weight =
                choose(ones_i, both) * choose(n - ones_i, ones_j - both) / choose(n, ones_j);
            let table = pc(
                n - ones_i - ones_j + both,
                ones_j - both,
                ones_i - both,
                both,
            );
            expected += weight * i_k_uncorrected(&table);
        }
        assert!((independence_bias(&pairs) - expected).abs() < 1e-9);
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
