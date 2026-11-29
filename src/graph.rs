pub struct DecodingGraph {
    n_checks: usize,
    edges: Vec<[u32; 2]>,
    is_logical: Vec<bool>, // qubit support of logical X/Z
}

impl DecodingGraph {
    pub fn repitition(d: usize) -> Self {
        assert!(d >= 2);
        let mut edges: Vec<[u32; 2]> = vec![[0, 0]; d];
        edges[0] = [d as u32 - 1, 0]; // left boundary
        edges[d - 1] = [d as u32 - 2, d as u32]; // right boundary
        for k in 1..=d - 2 {
            edges[k] = [(k as u32) - 1, k as u32];
        }
        let mut is_logical: Vec<bool> = vec![false; d];
        is_logical[0] = true;
        Self {
            n_checks: d - 1,
            edges: edges,
            is_logical: is_logical,
        }
    }

    // Compute what the stabilizer measurement would report for given error set
    pub fn syndrome(&self, errors: &[bool]) -> Vec<bool> {
        // errors[q] is true if qubit q had an error
        assert_eq!(errors.len(), self.edges.len());
        let mut result: Vec<bool> = vec![false; self.n_checks];
        for (k, qubit) in self.edges.iter().enumerate() {
            if errors[k] {
                // flip non-boundary stabilizers
                for qidx in qubit {
                    if (*qidx as usize) < self.n_checks {
                        result[*qidx as usize] = !result[*qidx as usize];
                    }
                }
            }
        }
        result
    }

    // Data qubits are assigned indices [0..d-2], boundary nodes lie above that
    pub fn is_boundary(&self, n: usize) -> bool {
        n >= self.n_checks
    }

    // Returns whether the encoded qubit is the same, given the provided errors
    // and list of corrections. Check if the result commutes with the logical operator.
    // Returns whether the codeword was flipped.
    pub fn logical_flipped(&self, errors: &[bool], correction: &[bool]) -> bool {
        assert_eq!(errors.len(), correction.len());
        assert_eq!(self.is_logical.len(), errors.len());
        errors
            .iter()
            .zip(correction.iter())
            .zip(self.is_logical.iter()) // (e^c) is the resultant bit of error correction
            .map(|((&e, &c), &l)| (e ^ c) & l) // commute with logical operator
            .fold(false, |acc, b| acc ^ b) // odd parity means not a codeword
    }
}

#[cfg(test)]
mod repitition_tests {
    use super::*;

    #[test]
    pub fn d5_X1X2() { // zero-based indexing for qubits/edges
        const d: usize = 5;
        let mut g: DecodingGraph = DecodingGraph::repitition(d);
        let errors = [false, true, true, false, false];
        let syndrome: Vec<bool> = g.syndrome(&errors);
        assert_eq!(syndrome, vec![true, false, true, false]);
        let correction = errors;
        let flipped = g.logical_flipped(&errors, &correction);
        assert!(!flipped);
    }

    #[test]
    pub fn d5_X0X4() {
        const d: usize = 5;
        let mut g: DecodingGraph = DecodingGraph::repitition(d);
        let errors = [true, false, false, false, true];
        let syndrome: Vec<bool> = g.syndrome(&errors);
        assert_eq!(syndrome, vec![true, false, false, true]);
        let correction = errors;
        let flipped = g.logical_flipped(&errors, &correction);
        assert!(!flipped);
    }

    #[test]
    pub fn d5_X0X1X2() {
        const d: usize = 5;
        let mut g: DecodingGraph = DecodingGraph::repitition(d);
        let errors = [true, true, true, false, false];
        let syndrome: Vec<bool> = g.syndrome(&errors);
        assert_eq!(syndrome, vec![false, false, true, false]);
        let correction = [false, false, false, true, true];
        let flipped = g.logical_flipped(&errors, &correction);
        assert!(flipped); // Logical error
    }

    #[test]
    pub fn d5_X0X1X2X3X4() {
        const d: usize = 5;
        let mut g: DecodingGraph = DecodingGraph::repitition(d);
        let errors = [true, true, true, true, true];
        let syndrome: Vec<bool> = g.syndrome(&errors);
        assert_eq!(syndrome, vec![false, false, false, false]);
        let correction = [false, false, false, false, false];
        let flipped = g.logical_flipped(&errors, &correction);
        assert!(flipped); // Logical error
    }

    #[test]
    pub fn d4_X0X1X2X3() {
        const d: usize = 4;
        let mut g: DecodingGraph = DecodingGraph::repitition(d);
        let errors = [true, true, true, true];
        let syndrome: Vec<bool> = g.syndrome(&errors);
        assert_eq!(syndrome, vec![false, false, false]);
        let correction = [false, false, false, false];
        let flipped = g.logical_flipped(&errors, &correction);
        assert!(flipped); // Logical error
    }

    #[test]
    pub fn is_boundary_v() {
        for d in 2..=9 {
            let g = DecodingGraph::repitition(d);
            for k in 0..d-1 {
                assert!(!g.is_boundary(k));
            }
            assert!(g.is_boundary(d-1));
            assert!(g.is_boundary(d));
        }
    }

    #[test]
    pub fn structural() {
        for d in 2..=9 {
            let mut counts: Vec<usize> = vec![0; d + 1];
            let g = DecodingGraph::repitition(d);
            for [u, v] in &g.edges {
                counts[*u as usize] += 1;
                counts[*v as usize] += 1;
            }
            for (v, &v_deg) in counts.iter().enumerate() {
                if g.is_boundary(v) {
                    assert_eq!(v_deg, 1);
                } else {
                    assert_eq!(v_deg, 2);
                }
            }
            assert_eq!(g.edges.len(), d);
            assert_eq!(g.is_logical.len(), d);
            assert_eq!(g.is_logical.iter().filter(|&&b| b).count(), 1);
            assert_eq!(g.is_logical.iter().position(|&b| b), Some(0));
        }
    }

}
