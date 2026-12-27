//! Exact homology inclusion ranks for small abstract simplicial filtrations.
//! Independent of geometric coordinates, floating-point filtration and physics.
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FiltrationError {
    Domain,
    Duplicate,
    MissingFace,
    LateFace,
}

#[derive(Debug, Clone)]
pub struct FiniteFiltration {
    cells: Vec<(Vec<u8>, i32)>,
    boundary: Vec<u64>,
}

fn insert_basis(basis: &mut [u64; 64], mut v: u64) -> bool {
    while v != 0 {
        let pivot = 63 - v.leading_zeros() as usize;
        if basis[pivot] == 0 {
            basis[pivot] = v;
            return true;
        }
        v ^= basis[pivot];
    }
    false
}

fn rank(vectors: impl IntoIterator<Item = u64>) -> usize {
    let mut basis = [0; 64];
    vectors.into_iter().filter(|&v| insert_basis(&mut basis, v)).count()
}

impl FiniteFiltration {
    /// A cell's vertices may be in arbitrary order; all nonempty codimension
    /// one faces must be supplied and born no later than the cell. Empty
    /// complexes are permitted; bound is 64 cells of dimension at most two.
    pub fn new(input: &[(Vec<u8>, i32)]) -> Result<Self, FiltrationError> {
        if input.len() > 64 {
            return Err(FiltrationError::Domain);
        }
        let mut map = BTreeMap::new();
        for (vertices, time) in input {
            let mut key = vertices.clone();
            key.sort_unstable();
            if key.is_empty() || key.len() > 3 || key.windows(2).any(|w| w[0] == w[1]) {
                return Err(FiltrationError::Domain);
            }
            if map.insert(key, *time).is_some() {
                return Err(FiltrationError::Duplicate);
            }
        }
        let cells: Vec<_> = map.into_iter().collect();
        let indexes: BTreeMap<_, _> = cells.iter().enumerate()
            .map(|(i, (key, _))| (key.clone(), i)).collect();
        let mut boundary = vec![0; cells.len()];
        for (i, (key, time)) in cells.iter().enumerate() {
            if key.len() == 1 { continue; }
            for j in 0..key.len() {
                let mut face = key.clone();
                face.remove(j);
                let id = *indexes.get(&face).ok_or(FiltrationError::MissingFace)?;
                if cells[id].1 > *time { return Err(FiltrationError::LateFace); }
                boundary[i] ^= 1_u64 << id;
            }
        }
        Ok(Self { cells, boundary })
    }

    pub fn levels(&self) -> Vec<i32> {
        let mut levels: Vec<_> = self.cells.iter().map(|c| c.1).collect();
        levels.sort_unstable();
        levels.dedup();
        levels
    }

    // Simultaneous elimination of boundary columns and original chain labels:
    // every dependent column yields an independent kernel vector.
    fn cycles(&self, dim: usize, time: i32) -> Vec<u64> {
        let mut pivots = [(0_u64, 0_u64); 64];
        let mut cycles = Vec::new();
        for (id, (vertices, birth)) in self.cells.iter().enumerate() {
            if vertices.len() != dim + 1 || *birth > time { continue; }
            let mut image = self.boundary[id];
            let mut chain = 1_u64 << id;
            while image != 0 {
                let pivot = 63 - image.leading_zeros() as usize;
                let (prev, coeff) = pivots[pivot];
                if prev == 0 {
                    pivots[pivot] = (image, chain);
                    break;
                }
                image ^= prev;
                chain ^= coeff;
            }
            if image == 0 { cycles.push(chain); }
        }
        cycles
    }

    /// rank(H_dim(K_source) -> H_dim(K_target)) over F2.
    /// Z(source)+B(target) modulo B(target) gives the image in H(target).
    pub fn inclusion_rank(&self, dim: usize, source: i32, target: i32)
        -> Result<usize, FiltrationError>
    {
        if dim > 2 || source > target { return Err(FiltrationError::Domain); }
        let boundaries: Vec<_> = self.cells.iter().enumerate()
            .filter(|(_, (v, t))| v.len() == dim + 2 && *t <= target)
            .map(|(i, _)| self.boundary[i]).collect();
        let b = rank(boundaries.iter().copied());
        Ok(rank(boundaries.into_iter().chain(self.cycles(dim, source))) - b)
    }
}


#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExactBar {
    pub dimension: usize,
    pub birth: i32,
    pub death: Option<i32>,
    pub multiplicity: usize,
}

impl FiniteFiltration {
    /// Exact half-open intervals obtained by discrete differences of the
    /// inclusion-rank table. Tied births enter simultaneously; zero-length
    /// bars are not present. All rows use the actual sorted distinct levels.
    pub fn barcode(&self, dim: usize) -> Result<Vec<ExactBar>, FiltrationError> {
        if dim > 2 { return Err(FiltrationError::Domain); }
        let levels = self.levels();
        let n = levels.len();
        if n == 0 { return Ok(Vec::new()); }
        let mut table = vec![vec![0_usize; n]; n];
        for i in 0..n {
            for j in i..n {
                table[i][j] = self.inclusion_rank(dim, levels[i], levels[j])?;
            }
        }
        let mut bars = Vec::new();
        for i in 0..n {
            let prev = |j: usize| if i == 0 { 0 } else { table[i-1][j] };
            for j in i+1..n {
                let x = table[i][j-1] + prev(j);
                let y = prev(j-1) + table[i][j];
                let multiplicity = x.checked_sub(y).ok_or(FiltrationError::Domain)?;
                if multiplicity > 0 {
                    bars.push(ExactBar { dimension: dim, birth: levels[i], death: Some(levels[j]), multiplicity });
                }
            }
            let multiplicity = table[i][n-1].checked_sub(prev(n-1)).ok_or(FiltrationError::Domain)?;
            if multiplicity > 0 {
                bars.push(ExactBar { dimension: dim, birth: levels[i], death: None, multiplicity });
            }
        }
        Ok(bars)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    // Independent enumeration of all chains and their boundary images.
    // Count distinct cosets literally: no elimination or rank identity.
    fn literal(cells: &[(Vec<u8>, i32)], dim: usize, s: i32, t: i32) -> usize {
        let ids: BTreeMap<_, _> = cells.iter().enumerate().map(|(i,c)| (c.0.clone(),i)).collect();
        let boundary = |v: &[u8]| -> u64 {
            if v.len() == 1 { return 0; }
            (0..v.len()).fold(0, |bits,j| {
                let mut face = v.to_vec();
                face.remove(j);
                bits ^ (1_u64 << ids[&face])
            })
        };
        let source: Vec<_> = cells.iter().enumerate().filter(|(_,c)| c.0.len()==dim+1 && c.1<=s).collect();
        let target: Vec<_> = cells.iter().filter(|c| c.0.len()==dim+2 && c.1<=t).collect();
        let mut b = BTreeSet::new();
        for m in 0..(1_usize<<target.len()) {
            b.insert(target.iter().enumerate().filter(|(i,_)| m & (1<<i)!=0)
                .fold(0,|v,(_,c)|v^boundary(&c.0)));
        }
        let mut cosets = BTreeSet::new();
        for m in 0..(1_usize<<source.len()) {
            let chosen: Vec<_> = source.iter().enumerate().filter(|(i,_)|m&(1<<i)!=0).map(|(_,x)|x).collect();
            if chosen.iter().fold(0,|v,(_,c)|v^boundary(&c.0))==0 {
                let chain = chosen.iter().fold(0,|v,(i,_)|v^(1_u64<<i));
                cosets.insert(b.iter().map(|x|x^chain).min().unwrap());
            }
        }
        let size = cosets.len();
        assert!(size.is_power_of_two());
        size.trailing_zeros() as usize
    }

    #[test]
    fn native_inclusion_rank_matches_literal_chain_cosets() {
        let mut cases = 0;
        for a in 0..=2 {
            for b in 0..=2 {
                for c in 0..=2 {
                    for fill in 0..=1 {
                        let cells = vec![(vec![0],0),(vec![1],0),(vec![2],0),
                            (vec![0,1],a),(vec![0,2],b),(vec![1,2],c),
                            (vec![0,1,2],a.max(b).max(c)+fill)];
                        let f = FiniteFiltration::new(&cells).unwrap();
                        for k in 0..=2 {
                            for s in -1..=3 {
                                for t in s..=3 {
                                    assert_eq!(f.inclusion_rank(k,s,t).unwrap(), literal(&cells,k,s,t));
                                    cases += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(cases,2430);
    }

    #[test]
    fn tied_and_delayed_cells_and_dimension_two() {
        let cells=vec![(vec![0],0),(vec![1],0),(vec![2],0),
            (vec![0,1],1),(vec![0,2],1),(vec![1,2],1),(vec![0,1,2],2)];
        let f=FiniteFiltration::new(&cells).unwrap();
        assert_eq!(f.levels(),vec![0,1,2]);
        assert_eq!(f.inclusion_rank(0,0,0),Ok(3));
        assert_eq!(f.inclusion_rank(0,0,1),Ok(1));
        assert_eq!(f.inclusion_rank(1,1,1),Ok(1));
        assert_eq!(f.inclusion_rank(1,1,2),Ok(0));
        let mut sphere=Vec::new();
        for mask in 1_u8..15 {
            let key=(0..4).filter(|&i|mask&(1<<i)!=0).collect::<Vec<u8>>();
            sphere.push((key,0));
        }
        assert_eq!(FiniteFiltration::new(&sphere).unwrap().inclusion_rank(2,0,0),Ok(1));
        assert!(FiniteFiltration::new(&[(vec![0,1],0)]).is_err());
        assert!(FiniteFiltration::new(&[(vec![0],1),(vec![1],0),(vec![0,1],0)]).is_err());
        assert!(FiniteFiltration::new(&[(vec![0,0],0)]).is_err());
        assert!(FiniteFiltration::new(&[(vec![0],0),(vec![0],1)]).is_err());
        assert_eq!(f.inclusion_rank(1,2,1),Err(FiltrationError::Domain));
        assert_eq!(FiniteFiltration::new(&[]).unwrap().inclusion_rank(2,-1,0),Ok(0));
    }

    #[test]
    fn exact_barcode_reconstructs_all_literal_ranks() {
        let mut checked = 0;
        let mut bars = 0;
        for a in 0..=2 {
            for b in 0..=2 {
                for c in 0..=2 {
                    for fill in 0..=1 {
                        let cells = vec![(vec![0],0),(vec![1],0),(vec![2],0),
                            (vec![0,1],a),(vec![0,2],b),(vec![1,2],c),
                            (vec![0,1,2],a.max(b).max(c)+fill)];
                        let f = FiniteFiltration::new(&cells).unwrap();
                        for dim in 0..=2 {
                            let intervals = f.barcode(dim).unwrap();
                            bars += intervals.iter().map(|b| b.multiplicity).sum::<usize>();
                            for s in -1..=3 {
                                for t in s..=3 {
                                    let reconstructed: usize = intervals.iter().filter(|b| b.birth<=s &&
                                        b.death.map_or(true, |death| death>t))
                                        .map(|b| b.multiplicity).sum();
                                    assert_eq!(reconstructed, literal(&cells,dim,s,t));
                                    checked += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!((checked,bars),(2430,137));
        let f = FiniteFiltration::new(&[(vec![0],i32::MIN),(vec![1],i32::MAX),
            (vec![0,1],i32::MAX)]).unwrap();
        assert_eq!(f.barcode(0),Ok(vec![ExactBar {dimension:0,birth:i32::MIN,death:None,multiplicity:1}]));
        assert_eq!(f.barcode(1),Ok(vec![]));
        assert!(f.barcode(3).is_err());
    }
}
