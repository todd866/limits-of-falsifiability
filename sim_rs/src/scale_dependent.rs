/// Assay 5: Scale-dependent falsifiability (Principle 1, companion script `04_scale_dependent.py`).
///
/// Reproduces BOTH:
/// 1. `archived_covariance_model`: the exact generative model in `04_scale_dependent.py`
///    (X_A ~ N(0, I), X_B ~ N(0, I + s^2 d d^T) — identical zero means!) tested with the script's
///    uncorrected best-of-10 single-coordinate t-test and regularized Hotelling's T^2, exposing
///    that both mean-based tests only measure Type-I error / variance-mismatch artifacts.
/// 2. `corrected_mean_shift_model`: actual mean shift X_B ~ N(s * d, I) tested with
///    Bonferroni-corrected single-coordinate t-test vs Hotelling's T^2 across the same
///    dimension × signal grid, showing the genuine low-D/high-signal vs high-D/low-signal transition.
use crate::rng::Rng;
use crate::stats::{f_pvalue_upper, fmt_f64, solve_linear, t_pvalue_two_sided};

fn sample_unit_dir(rng: &mut Rng, n_dims: usize) -> Vec<f64> {
    let mut d = vec![0.0; n_dims];
    let mut norm_sq = 0.0;
    for v in &mut d {
        let g = rng.normal();
        *v = g;
        norm_sq += g * g;
    }
    let inv = 1.0 / norm_sq.sqrt().max(1e-12);
    for v in &mut d {
        *v *= inv;
    }
    d
}

/// Exact `04_scale_dependent.py` generator: X_A ~ N(0, I), X_B = N(0, I) + s * z * d (zero mean shift!).
pub fn generate_covariance_shift(
    rng: &mut Rng,
    n_dims: usize,
    signal_strength: f64,
    n_samples: usize,
) -> (Vec<f64>, Vec<f64>) {
    let dir = sample_unit_dir(rng, n_dims);
    let mut x_a = vec![0.0; n_samples * n_dims];
    let mut x_b = vec![0.0; n_samples * n_dims];
    for v in &mut x_a {
        *v = rng.normal();
    }
    for row in 0..n_samples {
        let z = rng.normal() * signal_strength;
        for col in 0..n_dims {
            x_b[row * n_dims + col] = rng.normal() + z * dir[col];
        }
    }
    (x_a, x_b)
}

/// Mean-shift generator matching `04_scale_dependent.py`'s docstring: X_A ~ N(0, I), X_B ~ N(s * d, I).
pub fn generate_mean_shift(
    rng: &mut Rng,
    n_dims: usize,
    signal_strength: f64,
    n_samples: usize,
) -> (Vec<f64>, Vec<f64>) {
    let dir = sample_unit_dir(rng, n_dims);
    let mut x_a = vec![0.0; n_samples * n_dims];
    let mut x_b = vec![0.0; n_samples * n_dims];
    for v in &mut x_a {
        *v = rng.normal();
    }
    for row in 0..n_samples {
        for col in 0..n_dims {
            x_b[row * n_dims + col] = rng.normal() + signal_strength * dir[col];
        }
    }
    (x_a, x_b)
}

/// Standard pooled-variance two-sample Student t-test p-value on column `col`.
pub fn two_sample_ttest_pvalue(
    x_a: &[f64],
    x_b: &[f64],
    n_samples: usize,
    n_dims: usize,
    col: usize,
) -> f64 {
    let nf = n_samples as f64;
    let mut mean_a = 0.0;
    let mut mean_b = 0.0;
    for row in 0..n_samples {
        mean_a += x_a[row * n_dims + col];
        mean_b += x_b[row * n_dims + col];
    }
    mean_a /= nf;
    mean_b /= nf;
    let mut ssa = 0.0;
    let mut ssb = 0.0;
    for row in 0..n_samples {
        let da = x_a[row * n_dims + col] - mean_a;
        let db = x_b[row * n_dims + col] - mean_b;
        ssa += da * da;
        ssb += db * db;
    }
    let df = (2 * n_samples - 2) as f64;
    let sp2 = (ssa + ssb) / df;
    let se = (sp2 * (2.0 / nf)).sqrt();
    if se <= 1e-15 {
        return 1.0;
    }
    let t = (mean_a - mean_b) / se;
    t_pvalue_two_sided(t, df)
}

/// Best single-coordinate t-test across `min(n_dims, n_tests)` coordinates.
pub fn binary_ttest_reject(
    x_a: &[f64],
    x_b: &[f64],
    n_samples: usize,
    n_dims: usize,
    n_tests: usize,
    alpha: f64,
    bonferroni: bool,
) -> bool {
    let k = n_dims.min(n_tests);
    let mut min_p = 1.0_f64;
    for col in 0..k {
        let p = two_sample_ttest_pvalue(x_a, x_b, n_samples, n_dims, col);
        if p < min_p {
            min_p = p;
        }
    }
    let thr = if bonferroni { alpha / (k as f64) } else { alpha };
    min_p < thr
}

/// Regularized Hotelling's T^2 test matching `04_scale_dependent.py`.
pub fn hotelling_t2_reject(
    x_a: &[f64],
    x_b: &[f64],
    n_samples: usize,
    n_dims: usize,
    alpha: f64,
) -> bool {
    let nf = n_samples as f64;
    let mut mean_a = vec![0.0; n_dims];
    let mut mean_b = vec![0.0; n_dims];
    for row in 0..n_samples {
        for c in 0..n_dims {
            mean_a[c] += x_a[row * n_dims + c];
            mean_b[c] += x_b[row * n_dims + c];
        }
    }
    for c in 0..n_dims {
        mean_a[c] /= nf;
        mean_b[c] /= nf;
    }

    let mut diff = vec![0.0; n_dims];
    for c in 0..n_dims {
        diff[c] = mean_a[c] - mean_b[c];
    }

    let denom = (2 * n_samples - 2) as f64;
    let mut pooled = vec![vec![0.0; n_dims]; n_dims];
    for row in 0..n_samples {
        for i in 0..n_dims {
            let da_i = x_a[row * n_dims + i] - mean_a[i];
            let db_i = x_b[row * n_dims + i] - mean_b[i];
            for j in i..n_dims {
                let da_j = x_a[row * n_dims + j] - mean_a[j];
                let db_j = x_b[row * n_dims + j] - mean_b[j];
                pooled[i][j] += da_i * da_j + db_i * db_j;
            }
        }
    }
    for i in 0..n_dims {
        for j in i..n_dims {
            let v = pooled[i][j] / denom + if i == j { 0.01 } else { 0.0 };
            pooled[i][j] = v;
            pooled[j][i] = v;
        }
    }

    let Some(sol) = solve_linear(pooled, diff.clone()) else {
        return false;
    };
    let mut quad = 0.0;
    for i in 0..n_dims {
        quad += diff[i] * sol[i];
    }
    let t2 = 0.5 * nf * quad;
    let p = n_dims as f64;
    let n = (2 * n_samples) as f64;
    let d2 = n - p - 1.0;
    if d2 <= 0.0 {
        return false;
    }
    let f_stat = t2 * d2 / (p * (n - 2.0));
    f_pvalue_upper(f_stat, p, d2) < alpha
}

pub fn run_json() -> String {
    let dimensions = [2_usize, 5, 10, 20, 50, 100];
    // 8 evenly-spaced signal strengths from 0.1 to 2.0 (covering low, transition, and high regimes)
    let signal_strengths = [0.1_f64, 0.35, 0.6, 0.85, 1.1, 1.4, 1.7, 2.0];
    let n_samples = 200_usize;
    let n_trials = 40_usize;
    let alpha = 0.05_f64;
    let seed_base: u64 = 0xB105_0004_0000_0042;

    let mut archived_rows = Vec::new();
    let mut mean_shift_rows = Vec::new();

    for (di, &n_dims) in dimensions.iter().enumerate() {
        let mut arch_bin_vec = Vec::new();
        let mut arch_multi_vec = Vec::new();
        let mut ms_bin_vec = Vec::new();
        let mut ms_multi_vec = Vec::new();
        let mut ms_bin_80_thr: Option<f64> = None;
        let mut ms_multi_80_thr: Option<f64> = None;

        for (si, &sig) in signal_strengths.iter().enumerate() {
            let mut rng_a = Rng::new(seed_base + (di as u64) * 10_000 + (si as u64) * 100);
            let mut rng_m = Rng::new(seed_base + 500_000 + (di as u64) * 10_000 + (si as u64) * 100);

            let mut ab_hits = 0usize;
            let mut am_hits = 0usize;
            let mut mb_hits = 0usize;
            let mut mm_hits = 0usize;

            for _ in 0..n_trials {
                // 1. Exact archived 04_scale_dependent.py (covariance shift + uncorrected t-test + T^2)
                let (xa, xb) = generate_covariance_shift(&mut rng_a, n_dims, sig, n_samples);
                if binary_ttest_reject(&xa, &xb, n_samples, n_dims, 10, alpha, false) {
                    ab_hits += 1;
                }
                if hotelling_t2_reject(&xa, &xb, n_samples, n_dims, alpha) {
                    am_hits += 1;
                }

                // 2. Corrected mean-shift model (Bonferroni-corrected single-coord t-test vs Hotelling's T^2)
                let (ma, mb) = generate_mean_shift(&mut rng_m, n_dims, sig, n_samples);
                if binary_ttest_reject(&ma, &mb, n_samples, n_dims, 10, alpha, true) {
                    mb_hits += 1;
                }
                if hotelling_t2_reject(&ma, &mb, n_samples, n_dims, alpha) {
                    mm_hits += 1;
                }
            }

            let nt = n_trials as f64;
            let ab = (ab_hits as f64) / nt;
            let am = (am_hits as f64) / nt;
            let mb = (mb_hits as f64) / nt;
            let mm = (mm_hits as f64) / nt;

            arch_bin_vec.push(fmt_f64(ab));
            arch_multi_vec.push(fmt_f64(am));
            ms_bin_vec.push(fmt_f64(mb));
            ms_multi_vec.push(fmt_f64(mm));

            if ms_bin_80_thr.is_none() && mb >= 0.8 {
                ms_bin_80_thr = Some(sig);
            }
            if ms_multi_80_thr.is_none() && mm >= 0.8 {
                ms_multi_80_thr = Some(sig);
            }
        }

        let fmt_opt = |o: Option<f64>| match o {
            Some(v) => fmt_f64(v),
            None => "null".to_string(),
        };

        archived_rows.push(format!(
            "    {{\"n_dims\": {}, \"binary_uncorrected_reject_rate\": [{}], \"hotelling_t2_reject_rate\": [{}]}}",
            n_dims,
            arch_bin_vec.join(", "),
            arch_multi_vec.join(", "),
        ));
        mean_shift_rows.push(format!(
            "    {{\"n_dims\": {}, \"binary_bonferroni_power\": [{}], \"hotelling_t2_power\": [{}], \"binary_80pct_signal_threshold\": {}, \"multivariate_80pct_signal_threshold\": {}}}",
            n_dims,
            ms_bin_vec.join(", "),
            ms_multi_vec.join(", "),
            fmt_opt(ms_bin_80_thr),
            fmt_opt(ms_multi_80_thr),
        ));
    }

    let sig_list: Vec<String> = signal_strengths.iter().map(|&s| fmt_f64(s)).collect();

    format!(
        "{{\n  \"assay\": \"scale_dependent\",\n  \"seed_base\": {},\n  \"n_samples\": {},\n  \"n_trials\": {},\n  \"alpha\": {},\n  \"signal_strengths\": [{}],\n  \"archived_covariance_model_bug_repro\": [\n{}\n  ],\n  \"corrected_mean_shift_model\": [\n{}\n  ]\n}}\n",
        seed_base,
        n_samples,
        n_trials,
        fmt_f64(alpha),
        sig_list.join(", "),
        archived_rows.join(",\n"),
        mean_shift_rows.join(",\n"),
    )
}
