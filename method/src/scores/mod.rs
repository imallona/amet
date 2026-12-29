pub mod i_total;
pub mod jsd;
pub mod normalize;

/// Plug-in Shannon entropy in bits.
/// Counts that sum to 0 return 0.
pub fn shannon_entropy(counts: &[u32]) -> f64 {
    let n: u32 = counts.iter().sum();
    if n == 0 {
        return 0.0;
    }
    let n_f = n as f64;
    let mut h = 0.0;
    for &c in counts {
        if c > 0 {
            let p = c as f64 / n_f;
            h -= p * p.log2();
        }
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn entropy_uniform_2() {
        // {1, 1} -> log2(2) = 1.
        assert!((shannon_entropy(&[1, 1]) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn entropy_uniform_4() {
        // {1, 1, 1, 1} -> log2(4) = 2.
        assert!((shannon_entropy(&[1, 1, 1, 1]) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn entropy_degenerate_zero() {
        assert_eq!(shannon_entropy(&[5, 0, 0, 0]), 0.0);
    }

    #[test]
    fn entropy_empty_zero() {
        assert_eq!(shannon_entropy(&[0, 0]), 0.0);
    }
}
