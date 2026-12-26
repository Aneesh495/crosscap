//! Finite cyclic boundary label words considered up to change of start
//! vertex, optionally up to reversal. This is not a surface isomorphism
//! test: adjacency outside the one labeled boundary is not represented.

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BoundaryLabelOrbit {
    pub oriented_key: Vec<u32>,
    pub reversed_key: Vec<u32>,
    pub unoriented_key: Vec<u32>,
    pub primitive_period: usize,
    pub rotation_stabilizer: usize,
    pub effective_dihedral_order: usize,
    pub effective_dihedral_stabilizer: usize,
    pub distinct_unoriented_words: usize,
    pub reversal_equivalent: bool,
}

fn rotation(word: &[u32], offset: usize) -> Vec<u32> {
    word[offset..].iter().chain(word[..offset].iter()).copied().collect()
}

fn key_period(word: &[u32]) -> (Vec<u32>, usize) {
    let mut best = word.to_vec();
    let mut period = word.len();
    for offset in 1..word.len() {
        let candidate = rotation(word, offset);
        if candidate.as_slice() == word {
            period = period.min(offset);
        }
        if candidate < best {
            best = candidate;
        }
    }
    (best, period)
}

/// Classify a bounded nonempty abstract boundary sequence. Reversal being
/// equivalent to some rotation is precisely the condition under which
/// reflection does not double the unoriented orbit. For n=1,2 the effective
/// dihedral action has only n distinct permutations, not nominal order 2n.
pub fn classify_boundary_labels(word: &[u32]) -> Option<BoundaryLabelOrbit> {
    let n = word.len();
    if n == 0 || n > 256 { return None; }
    let (oriented, period) = key_period(word);
    let reversed: Vec<_> = word.iter().rev().copied().collect();
    let (reverse_key, _) = key_period(&reversed);
    let equivalent = oriented == reverse_key;
    let orbit = if equivalent { period } else { 2*period };
    let effective = if n <= 2 { n } else { 2*n };
    Some(BoundaryLabelOrbit {
        unoriented_key: oriented.clone().min(reverse_key.clone()),
        oriented_key: oriented,
        reversed_key: reverse_key,
        primitive_period: period,
        rotation_stabilizer: n/period,
        effective_dihedral_order: effective,
        effective_dihedral_stabilizer: effective/orbit,
        distinct_unoriented_words: orbit,
        reversal_equivalent: equivalent,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn direct_orbit_sets_verify_oriented_and_unoriented_keys() {
        for n in 1..=7 {
            for raw in 0..3_usize.pow(n as u32) {
                let mut v = raw;
                let word: Vec<_> = (0..n).map(|_| { let x = (v%3) as u32; v/=3; x }).collect();
                let forward: BTreeSet<Vec<u32>> = (0..n).map(|r| (0..n).map(|i| word[(i+r)%n]).collect()).collect();
                let reverse: BTreeSet<Vec<u32>> = (0..n).map(|r| (0..n).map(|i| word[(n+r-i)%n]).collect()).collect();
                let all: BTreeSet<_> = forward.union(&reverse).cloned().collect();
                let report = classify_boundary_labels(&word).unwrap();
                assert_eq!(&report.oriented_key, forward.first().unwrap());
                assert_eq!(&report.reversed_key, reverse.first().unwrap());
                assert_eq!(&report.unoriented_key, all.first().unwrap());
                assert_eq!(report.primitive_period, forward.len());
                assert_eq!(report.distinct_unoriented_words, all.len());
                assert_eq!(report.rotation_stabilizer*forward.len(), n);
                assert_eq!(report.effective_dihedral_stabilizer*all.len(), report.effective_dihedral_order);
                assert_eq!(report.reversal_equivalent, forward == reverse);
            }
        }
        assert_eq!(classify_boundary_labels(&[0,1,2]).unwrap().distinct_unoriented_words, 6);
        assert_eq!(classify_boundary_labels(&[0,1,0,1]).unwrap().distinct_unoriented_words, 2);
        assert!(classify_boundary_labels(&[]).is_none());
    }
}
