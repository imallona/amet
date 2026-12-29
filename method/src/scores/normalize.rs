//! i_norm and jsd_norm divide a score by the binary entropy H(p) of mean methylation p.
//! H(p) goes to 0 at the edges, so both are None unless 0.1 <= p < 0.9.

/// Inclusive.
pub const METH_LO: f64 = 0.1;
/// Exclusive.
pub const METH_HI: f64 = 0.9;

/// H(p) in bits; 0 at p <= 0 or p >= 1.
pub fn shannon_binary(p: f64) -> f64 {
    if p <= 0.0 || p >= 1.0 {
        0.0
    } else {
        -p * p.log2() - (1.0 - p) * (1.0 - p).log2()
    }
}

fn in_allowed_range(p: f64) -> bool {
    (METH_LO..METH_HI).contains(&p)
}

/// i_total / (k_max * H(mean_meth)); None outside the allowed range.
pub fn i_norm(i_total: f64, k_max: f64, mean_meth: f64) -> Option<f64> {
    if !in_allowed_range(mean_meth) {
        return None;
    }
    let denom = k_max * shannon_binary(mean_meth);
    if denom > 0.0 {
        Some(i_total / denom)
    } else {
        None
    }
}

/// jsd / (2 * H(mean_meth_mean)); None outside the allowed range.
pub fn jsd_norm(jsd: f64, mean_meth_mean: f64) -> Option<f64> {
    if !in_allowed_range(mean_meth_mean) {
        return None;
    }
    let denom = 2.0 * shannon_binary(mean_meth_mean);
    if denom > 0.0 { Some(jsd / denom) } else { None }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shannon_binary_half_is_one_bit() {
        assert!((shannon_binary(0.5) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn shannon_binary_extremes_are_zero() {
        assert_eq!(shannon_binary(0.0), 0.0);
        assert_eq!(shannon_binary(1.0), 0.0);
        assert_eq!(shannon_binary(-0.1), 0.0);
        assert_eq!(shannon_binary(1.5), 0.0);
    }

    #[test]
    fn shannon_binary_at_range_edge() {
        // H(0.1) = H(0.9) ~ 0.468996 bits.
        assert!((shannon_binary(0.1) - 0.4689956).abs() < 1e-6);
        assert!((shannon_binary(0.9) - 0.4689956).abs() < 1e-6);
    }

    #[test]
    fn i_norm_in_band_divides_by_k_times_entropy() {
        // mean_meth 0.5 -> H = 1 bit, k_max 3 -> denominator 3.
        assert!((i_norm(3.0, 3.0, 0.5).unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn i_norm_allowed_range_is_lo_inclusive_hi_exclusive() {
        assert!(i_norm(1.0, 3.0, 0.1).is_some());
        assert!(i_norm(1.0, 3.0, 0.9).is_none());
    }

    #[test]
    fn i_norm_outside_allowed_range_is_none() {
        assert!(i_norm(1.0, 3.0, 0.05).is_none());
        assert!(i_norm(1.0, 3.0, 0.95).is_none());
        assert!(i_norm(1.0, 3.0, 0.0).is_none());
        assert!(i_norm(1.0, 3.0, 1.0).is_none());
    }

    #[test]
    fn i_norm_zero_k_max_is_none() {
        assert!(i_norm(1.0, 0.0, 0.5).is_none());
    }

    #[test]
    fn jsd_norm_in_band_divides_by_two_entropy() {
        // mean_meth 0.5 -> H = 1 bit -> denominator 2.
        assert!((jsd_norm(1.0, 0.5).unwrap() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn jsd_norm_outside_allowed_range_is_none() {
        assert!(jsd_norm(1.0, 0.05).is_none());
        assert!(jsd_norm(1.0, 0.9).is_none());
        assert!(jsd_norm(1.0, 0.95).is_none());
    }
}
