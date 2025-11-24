use crypto::rq::{Rq, N, Q};
use crypto::traits::{Group, ScalarField};
use crypto::zq::Zq;
use crate::compute::*;
use nalgebra::{DMatrix, DVector};
use crate::types::GHProof;

#[derive(Clone)]
pub struct GreyHound {
    pub n: usize,           // Number of rows for matrices A and B
    pub m: usize,           // Block size
    pub r: usize,           // Number of blocks
    pub b0: i32,            // Inner commitment base
    pub b1: i32,            // Outer commitment base
    pub a: DMatrix<Rq>,     // Matrix A \in R_q^{n × δ0 m}
    pub b: DMatrix<Rq>,     // Matrix B \in R_q^{n × n δ r}
    pub d: DMatrix<Rq>,     // Matrix D \in R_q^{n × δ r}
}

impl GreyHound {
    /// Setup: Generate public parameters
    /// - lambda: Security parameter
    /// - n, m, r: Block parameters, satisfying N = m * r * d
    /// - b0, b1: Gadget decomposition bases
    pub fn setup(n: usize, m: usize, r: usize, b0: i32, b1: i32, a: DMatrix<Rq>, b: DMatrix<Rq>, d: DMatrix<Rq>) -> Self {
        GreyHound { n, m, r, b0, b1, a, b, d }
    }

    /// Commit: Generate a commitment for polynomial f \in R_q^{<M}[X] (M = m*r)
    /// - f: Input polynomial, coefficient vector length M <= m*r
    /// Returns: (u, st), where u is the commitment, st is the decommitment state
    pub fn commit(&self, f: &DVector<Rq>) -> (DVector<Rq>, Vec<(DVector<Rq>, DVector<Rq>)>) {
        assert!(f.len() <= self.m * self.r, "Polynomial degree exceeds m*r");
        let delta = (Q as f64).log(self.b1 as f64).floor() as usize + 1;

        // Store inner commitments and outer decompositions
        let mut st = Vec::with_capacity(self.r);
        let mut t_hat = DVector::from_element(self.n * delta * self.r, Rq::zero(0));

        // Process each block i = 1..r
        for i in 0..self.r {
            // Manually extract f_i = [f_{(i-1)m}, ..., f_{im-1}] \in R_q^m
            let start = i * self.m;
            let end = ((i + 1) * self.m).min(f.len());
            let len = end.saturating_sub(start); // Safely handle end < start

            // Manually construct f_i
            let mut f_i: DVector<Rq> = DVector::from_element(self.m, Rq::zero(0));
            for j in 0..len {
                f_i[j] = f[start + j];
            }
            // If len < m, f_i is already zero-padded (from_element initializes to zero)

            // Compute s_i = G^{-1}_{b0,m}(f_i)
            let s_i = gadget_decompose(self.b0, self.m, &f_i);
            // Compute inner commitment t_i = A s_i
            let t_i = matrix_vector_mul(&self.a, &s_i);
            // Compute outer decomposition t_hat_i = G^{-1}_{b1,n}(t_i)
            let t_hat_i = gadget_decompose(self.b1, self.n, &t_i);
            // Store t_hat_i in the corresponding block of t_hat
            for j in 0..(self.n * delta) {
                t_hat[i * self.n * delta + j] = t_hat_i[j];
            }
            // Save decommitment state
            st.push((s_i, t_hat_i));
        }

        // Compute outer commitment u = B t_hat
        let u = matrix_vector_mul(&self.b, &t_hat);

        (u, st)
    }

    /// Evaluate: Compute the evaluation of polynomial f at point x and generate a proof
    /// - f: Input polynomial, coefficient vector length M <= m*r
    /// - u: Commitment to the polynomial
    /// - x: Evaluation point in Z_q
    /// - st: Decommitment state from the commit phase
    /// Returns: (y, proof), where y is the evaluation f(x) \in R_q, and proof is the GHProof
    pub fn eval(
        &self,
        f: &DVector<Rq>,
        u: &DVector<Rq>,
        x: Zq,
        st: &Vec<(DVector<Rq>, DVector<Rq>)>,
    ) -> (Rq, GHProof) {
        assert!(f.len() <= self.m * self.r, "Polynomial degree exceeds m*r");
        assert_eq!(st.len(), self.r, "Decommitment state length must be r");

        // Compute y = f(x) \in R_q
        let mut y = Rq::zero(0);
        let x_pow = DVector::from_fn(f.len(), |i, _| {
            let mut pow = Zq::one();
            for _ in 0..i {
                pow = pow * x;
            }
            pow
        });
        for i in 0..f.len() {
            y = y + f[i] * x_pow[i]; // Rq: Mul<Zq>
        }

        // Construct a = [1, x, x^2, ..., x^{m-1}] \in Z_q^m
        let a = DVector::from_fn(self.m, |i, _| {
            let mut pow = Zq::one();
            for _ in 0..i {
                pow = pow * x;
            }
            pow
        });

        // Compute w^T = a^T [s_1 | ... | s_r]
        let mut w = DVector::from_element(self.r, Rq::zero(0));
        for i in 0..self.r {
            let (s_i, _) = &st[i];
            // Compute G_{b0,m} s_i
            let g_s_i = gadget_matrix_multiply(self.b0, self.m, s_i);
            // Compute w[i] = a^T (G_{b0,m} s_i)
            for j in 0..self.m {
                w[i] = w[i] + g_s_i[j] * a[j]; // Rq: Mul<Zq>
            }
        }

        // Compute w_hat = G^{-1}_{b1,r}(w)
        let delta = (Q as f64).log(self.b1 as f64).floor() as usize + 1;
        let delta0 = (Q as f64).log(self.b0 as f64).floor() as usize + 1;
        let w_hat = gadget_decompose(self.b1, self.r, &w);

        // Compute v = D w_hat
        let v = matrix_vector_mul(&self.d, &w_hat);

        // Generate challenge c \in R_q^r
        let c = generate_challenge(&v, u, &x, &y, self.r);
        // Compute z = [s_1 | ... | s_r] c
        let mut z = DVector::from_element(self.m * delta0, Rq::zero(0));
        for i in 0..self.r {
            let (s_i, _) = &st[i];
            for j in 0..(self.m * delta0) {
                z[j] = z[j] + s_i[j] * c[i]; // Rq: Mul<Zq>
            }
        }

        // Construct t_hat (from st)
        let mut t_hat = DVector::from_element(self.n * delta * self.r, Rq::zero(0));
        for i in 0..self.r {
            let (_, t_hat_i) = &st[i];
            for j in 0..(self.n * delta) {
                t_hat[i * self.n * delta + j] = t_hat_i[j];
            }
        }
        (y, GHProof { v, w_hat, t_hat, z })
    }

    /// Verify Evaluation: Verify the evaluation proof for polynomial f at point x
    /// - u: Commitment to the polynomial
    /// - x: Evaluation point in Z_q
    /// - y: Claimed evaluation result f(x) \in R_q
    /// - proof: GHProof containing v, w_hat, t_hat, and z
    /// Returns: true if the proof is valid, false otherwise
    pub fn eval_verify(
        &self,
        u: &DVector<Rq>,
        x: &Zq,
        y: &Rq,
        proof: &GHProof
    ) -> bool {
        let v = &proof.v;
        let w_hat = &proof.w_hat;
        let t_hat = &proof.t_hat;
        let z = &proof.z;

        let delta0 = (Q as f64).log(self.b0 as f64).floor() as usize + 1;
        let delta = (Q as f64).log(self.b1 as f64).floor() as usize + 1;
        let d = N;
        // Verify input lengths
        if v.len() != self.n || w_hat.len() != delta * self.r || t_hat.len() != self.n * delta * self.r || z.len() != self.m * delta0 {
            return false;
        }

        let kappa = ((2 * N) / 3) as f64;

        // Norm check
        let norm_bound = 0.5 * ((self.b1 as f64).powi(2) * (self.n as f64 + 1.0) * (delta as f64) * (self.r as f64) * (d as f64) +
            (self.r as f64 * kappa * self.b0 as f64).powi(2) * (self.m as f64) * (d as f64)).sqrt();
        let combined = DVector::from_vec([w_hat.as_slice(), t_hat.as_slice(), z.as_slice()].concat());
        if l2_norm(&combined) > norm_bound {
            return false;
        }

        // Generate challenge c
        let c = generate_challenge(v, u, x, y, self.r);

        // Construct a = [1, x, x^2, ..., x^{m-1}] \in Z_q^m
        let a = DVector::from_fn(self.m, |i, _| {
            let mut pow = Zq::one();
            for _ in 0..i {
                pow = pow * *x;
            }
            pow
        });

        // Construct b = [1, x^m, (x^m)^2, ..., (x^m)^{r-1}] \in Z_q^r
        let b = DVector::from_fn(self.r, |i, _| {
            let mut pow = Zq::one();
            for _ in 0..(i * self.m) {
                pow = pow * *x;
            }
            pow
        });

        // Check 1: D w_hat = v
        let d_w_hat = matrix_vector_mul(&self.d, w_hat);
        if d_w_hat != *v {
            return false;
        }

        // Check 2: B t_hat = u
        let b_t_hat = matrix_vector_mul(&self.b, t_hat);
        if b_t_hat != *u {
            return false;
        }

        // Check 3: b^T G_{b1,r} w_hat = y
        let g_w_hat = gadget_matrix_multiply(self.b1, self.r, w_hat);
        let mut b_g_w = Rq::zero(0);
        for i in 0..self.r {
            b_g_w = b_g_w + g_w_hat[i] * b[i]; // Rq: Mul<Zq>
        }
        if b_g_w != *y {
            return false;
        }

        // Check 4: c^T G_{b1,r} w_hat = a^T G_{b0,m} z
        let mut c_g_w = Rq::zero(0);
        for i in 0..self.r {
            c_g_w = c_g_w + g_w_hat[i] * c[i]; // Rq: Mul<Zq>
        }

        let g_z = gadget_matrix_multiply(self.b0, self.m, z);
        let mut a_g_z = Rq::zero(0);
        for j in 0..self.m {
            a_g_z = a_g_z + g_z[j] * a[j]; // Rq: Mul<Zq>
        }
        if c_g_w != a_g_z {
            return false;
        }

        // Check 5: (c^T \otimes G_{b1,n}) t_hat = A z
        let a_z = matrix_vector_mul(&self.a, z);
        let mut c_g_t = DVector::from_element(self.n, Rq::zero(0));
        for i in 0..self.r {
            // Manually extract t_hat_i
            let mut t_hat_i = DVector::from_element(self.n * delta, Rq::zero(0));
            for j in 0..(self.n * delta) {
                t_hat_i[j] = t_hat[i * self.n * delta + j];
            }
            let g_t_hat_i = gadget_matrix_multiply(self.b1, self.n, &t_hat_i);
            for j in 0..self.n {
                c_g_t[j] = c_g_t[j] + g_t_hat_i[j] * c[i]; // Rq: Mul<Zq>
            }
        }
        if c_g_t != a_z {
            return false;
        }

        true
    }
}

#[cfg(test)]
mod test_greyhound {
    use crate::greyhound::GreyHound;
    use nalgebra::{DMatrix, DVector};
    use rand::thread_rng;
    use std::time::Instant;
    use crypto::rq::{Rq, Q};
    use crypto::traits::Group;
    use crypto::zq::Zq;
    use crate::types::{GHProof, RQ_BYTES};

    #[test]
    fn test() {
        let mut rng = thread_rng();
        // Parameter settings
        let n = 18;
        let m = 21;
        let r = 2;
        let b0 = 6;
        let b1 = 6;
        let m_max = m * r;

        let delta0 = (Q as f64).log(b0 as f64).floor() as usize + 1;
        let delta = (Q as f64).log(b1 as f64).floor() as usize + 1;
        // Generate random matrix A \in R_q^{n × δ0 m}
        let a = DMatrix::from_fn(n, (delta0) * m, |i, _| Rq::random(&mut rng, i as u16, 0));
        // Generate random matrix B \in R_q^{n × n δ r}
        let gap = n * (delta0 + 1) * m;
        let b = DMatrix::from_fn(n, n * (delta) * r, |i, _| Rq::random(&mut rng, (gap + i) as u16, 0));
        let gap = n * (delta0 + 1) * m + n * n * delta * r;
        let d = DMatrix::from_fn(n, (delta) * r, |i, _| Rq::random(&mut rng, (gap + i) as u16, 0));

        // Initialize GreyHound
        let gh = GreyHound::setup(n, m, r, b0, b1, a, b, d);
        // Create test polynomial f \in R_q^{<M}[X], M <= m*r
        let f = DVector::from_fn(m_max, |i, _| Rq::random(&mut rng, i as u16, 0));

        // Execute commit
        // Measure commit runtime
        let start = Instant::now();
        let (u, st) = gh.commit(&f);
        let duration = start.elapsed();
        println!("Commit time: {:?}", duration);

        let start = Instant::now();
        let mut flag = true;
        let mut temp = Vec::new();
        for i in 1..(3 * m_max / 2 + 1) as i32 {
            // Eval
            let x = Zq::new(i);
            let (y, proof) = gh.eval(&f, &u, x, &st);
            if flag {
                temp.push((x, y, proof));
                flag = false
            }
        }
        let duration = start.elapsed();
        println!("eval time for {} parties: {:?}", (3 * m_max / 2 + 1), duration);
        let size_mb_eval = temp[0].2.size_bytes();
        println!("size of a single proof: {}KB", size_mb_eval/1024);
        println!("size of a single eval point: {}KB", RQ_BYTES/1024);

        let (x, y, proof) = &temp[0];
        let start = Instant::now();
        assert!(gh.eval_verify(&u, x, &y, &proof), "Proof verification failed");
        let duration = start.elapsed();
        println!("verify time: {:?}", duration);

        let serialized = serde_json::to_string(&proof).expect("Serialization failed");
        let deserialized: GHProof = serde_json::from_str(&serialized).expect("Deserialization failed");
        assert_eq!(proof.v, deserialized.v);
        assert_eq!(proof.w_hat, deserialized.w_hat);
        assert_eq!(proof.t_hat, deserialized.t_hat);
        assert_eq!(proof.z, deserialized.z);
        assert!(gh.eval_verify(&u, x, y, &deserialized), "Deserialized proof verification failed");
    }
}