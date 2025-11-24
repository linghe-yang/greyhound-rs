use crypto::rq::{Rq, N, Q};
use crypto::traits::Group;
use crypto::zq::Zq;
use crystals_dilithium::poly::{caddq, reduce, Poly};
use nalgebra::{DMatrix, DVector};
use rand::{Rng, SeedableRng};
use rand::rngs::StdRng;
use sha2::{Digest, Sha256};

pub fn gadget_decompose(b: i32, m: usize, f: &DVector<Rq>) -> DVector<Rq> {
    assert_eq!(f.len(), m, "f.len must be m");
    assert!(b >= 2, "b must >= 2");

    // δ = floor(log_b (q))
    let delta = (Q as f64).log(b as f64).floor() as usize + 1;

    let d = N as usize;

    let mut s = DVector::from_element((delta) * m, Rq::zero(0));

    for i in 0..m {
        let mut poly = f[i].poly;
        reduce(&mut poly);
        caddq(&mut poly);

        // j \in 0..d
        for j in 0..d {
            let mut c= poly.coeffs[j].clone();

            // c = sum_{k=0}^{δ-1} u_k * b^k
            for k in 0..delta {
                let u_k = c % b;
                // s[k * m + i].poly.coeffs[j] = u_k;
                s[i * delta + k].poly.coeffs[j] = u_k;
                c /= b;
            }

            if c != 0 {
                panic!("gadget error");
            }
        }
    }

    s
}


pub fn gadget_reconstruct(b: i32, m: usize, s: &DVector<Rq>) -> DVector<Rq> {
    assert!(b >= 2, "b must >= 2");

    // δ = floor(log_b q)
    let delta = (Q as f64).log(b as f64).floor() as usize + 1;
    assert_eq!(s.len(), (delta) * m, "s must = δ*m");

    // G_{b,m} * s
    let mut computed_f = DVector::from_element(m, Rq::zero(0));

    // f_i = sum_{k=0}^δ b^k * s_{k*m + i}
    for i in 0..m {
        let mut sum = Rq::zero(0);
        for k in 0..delta {
            // let s_ki = s[k * m + i];
            let s_ki = s[i * delta + k];
            let term = s_ki * Zq::new(b.pow(k as u32));
            sum = sum + term;
        }
        computed_f[i] = sum;
    }
    computed_f
}


pub fn matrix_vector_mul(a: &DMatrix<Rq>, s: &DVector<Rq>) -> DVector<Rq> {
    assert_eq!(a.ncols(), s.len(), "matrix col mismatch vector row");
    let rows = a.nrows();
    let cols = a.ncols();

    let mut result = DVector::from_element(rows, Rq::zero(0));
    for i in 0..rows {
        let mut sum = Rq::zero(0);
        for j in 0..cols {
            // sum += A[i,j] * s[j]
            sum = sum + a[(i, j)] * s[j];
        }
        result[i] = sum;
    }
    result
}

pub fn generate_challenge(
    v: &DVector<Rq>,
    u: &DVector<Rq>,
    x: &Zq,
    y: &Rq,
    r: usize,
) -> DVector<Rq> {
    let mut hasher = Sha256::new();
    for i in 0..v.len() {
        hasher.update(v[i].to_bytes());
    }
    for i in 0..u.len() {
        hasher.update(u[i].to_bytes());
    }
    hasher.update(x.to_bytes());
    hasher.update(y.to_bytes());
    let hash = hasher.finalize();
    let mut seeded_rng = StdRng::from_seed(hash.into());
    DVector::from_fn(r, |_, _| {
        let mut coeffs = [0i32; N as usize];
        for j in 0..N as usize {
            coeffs[j] = seeded_rng.gen_range(-1..=1);
        }
        let mut poly = Poly::default();
        poly.coeffs = coeffs;
        Rq { poly }
    })
}

pub fn l2_norm(v: &DVector<Rq>) -> f64 {
    let d = N as usize;
    let q = Q as f64;
    let mut sum = 0.0;
    for i in 0..v.len() {
        for j in 0..d {
            let coeff = v[i].poly.coeffs[j].clone() as f64;
            let coeff = if coeff > q / 2.0 { coeff - q } else { coeff };
            sum += coeff * coeff;
        }
    }
    sum.sqrt()
}