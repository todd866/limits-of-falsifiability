/// Assay 2: Binary projection in high-dimensional Gaussian mixtures.
/// Reproduces companion simulation `01_binary_projection.py` (random shift direction)
/// AND contrasts it with the VoR Audit F1 sufficient-statistic case (axis-aligned target).
use crate::rng::Rng;
use crate::stats::{fmt_f64, norm_cdf};

pub struct GaussianDataset {
    pub n_dims: usize,
    pub n_per_class: usize,
    pub x_a: Vec<f64>, // row-major n_per_class x n_dims
    pub x_b: Vec<f64>, // row-major n_per_class x n_dims
}

/// Generate N(0, I) vs N(separation * unit_dir, I).
pub fn generate_gaussian_pair(
    rng: &mut Rng,
    n_dims: usize,
    n_per_class: usize,
    separation: f64,
    axis_aligned: bool,
) -> GaussianDataset {
    let mut dir = vec![0.0; n_dims];
    if axis_aligned {
        dir[0] = 1.0;
    } else {
        let mut norm_sq = 0.0;
        for d in &mut dir {
            let v = rng.normal();
            *d = v;
            norm_sq += v * v;
        }
        let inv = 1.0 / norm_sq.sqrt().max(1e-12);
        for d in &mut dir {
            *d *= inv;
        }
    }

    let mut x_a = vec![0.0; n_per_class * n_dims];
    let mut x_b = vec![0.0; n_per_class * n_dims];
    for v in &mut x_a {
        *v = rng.normal();
    }
    for row in 0..n_per_class {
        for col in 0..n_dims {
            x_b[row * n_dims + col] = rng.normal() + separation * dir[col];
        }
    }
    GaussianDataset {
        n_dims,
        n_per_class,
        x_a,
        x_b,
    }
}

/// Single-feature binary threshold accuracy matching `01_binary_projection.py`:
/// predict 1 if x[feat] > threshold else 0 (direction-fixed, as in the Python script),
/// plus sign-optimal version `max(acc, 1 - acc)`.
pub fn single_feature_binary_accuracy(
    ds: &GaussianDataset,
    feat: usize,
    threshold: f64,
) -> (f64, f64) {
    let mut correct_a = 0usize;
    let mut correct_b = 0usize;
    for row in 0..ds.n_per_class {
        if ds.x_a[row * ds.n_dims + feat] <= threshold {
            correct_a += 1;
        }
        if ds.x_b[row * ds.n_dims + feat] > threshold {
            correct_b += 1;
        }
    }
    let acc_fixed = 0.5 * (correct_a as f64 + correct_b as f64) / (ds.n_per_class as f64);
    let acc_signed = acc_fixed.max(1.0 - acc_fixed);
    (acc_fixed, acc_signed)
}

/// L2-regularized logistic regression trained via gradient descent with backtracking / fixed
/// well-conditioned step on standardized-scale N(0,I) features, evaluated with 5-fold CV.
pub fn logistic_regression_cv5(ds: &GaussianDataset, l2_lambda: f64) -> f64 {
    let n_total = 2 * ds.n_per_class;
    let d = ds.n_dims;

    // Interleave A and B deterministically so every fold is balanced (exact 50/50 split).
    let mut xs = vec![0.0; n_total * d];
    let mut ys = vec![0.0; n_total];
    for i in 0..ds.n_per_class {
        let row_a = 2 * i;
        let row_b = 2 * i + 1;
        xs[row_a * d..(row_a + 1) * d].copy_from_slice(&ds.x_a[i * d..(i + 1) * d]);
        ys[row_a] = 0.0;
        xs[row_b * d..(row_b + 1) * d].copy_from_slice(&ds.x_b[i * d..(i + 1) * d]);
        ys[row_b] = 1.0;
    }

    let folds = 5usize;
    let fold_size = n_total / folds;
    let mut total_correct = 0usize;
    let mut total_eval = 0usize;

    for fold in 0..folds {
        let val_start = fold * fold_size;
        let val_end = if fold + 1 == folds {
            n_total
        } else {
            val_start + fold_size
        };
        let n_train = n_total - (val_end - val_start);

        let mut w = vec![0.0; d];
        let mut bias = 0.0_f64;
        let mut grad_w = vec![0.0; d];

        // Smooth L2-regularized logistic loss; L-Lipschitz constant <= 0.25 * max_eig + l2/n_train.
        // Using step size lr = 0.5 / (1.0 + d as f64 / n_train as f64) converges cleanly in 250 steps.
        let lr = 0.8 / (1.0 + (d as f64) / (n_train as f64));
        let reg = l2_lambda / (n_train as f64);

        for _ in 0..250 {
            grad_w.fill(0.0);
            let mut grad_b = 0.0;
            for i in 0..n_total {
                if i >= val_start && i < val_end {
                    continue;
                }
                let row = &xs[i * d..(i + 1) * d];
                let mut z = bias;
                for j in 0..d {
                    z += w[j] * row[j];
                }
                let p = 1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp());
                let diff = p - ys[i];
                grad_b += diff;
                for j in 0..d {
                    grad_w[j] += diff * row[j];
                }
            }
            let inv_n = 1.0 / (n_train as f64);
            bias -= lr * grad_b * inv_n;
            for j in 0..d {
                w[j] -= lr * (grad_w[j] * inv_n + reg * w[j]);
            }
        }

        for i in val_start..val_end {
            let row = &xs[i * d..(i + 1) * d];
            let mut z = bias;
            for j in 0..d {
                z += w[j] * row[j];
            }
            let pred = if z > 0.0 { 1.0 } else { 0.0 };
            if (pred - ys[i]).abs() < 0.5 {
                total_correct += 1;
            }
            total_eval += 1;
        }
    }
    (total_correct as f64) / (total_eval as f64)
}

pub fn run_json() -> String {
    let dimensions = [2_usize, 5, 10, 20, 50, 100, 200];
    let n_per_class = 500_usize;
    let separation = 1.0_f64;
    let n_trials = 10_usize;
    let seed_base: u64 = 0xB105_0001_0000_0042;
    let bayes_full = norm_cdf(0.5 * separation);

    let mut rows = Vec::new();
    for (idx, &n_dims) in dimensions.iter().enumerate() {
        let mut sum_best_fixed = 0.0;
        let mut sum_best_signed = 0.0;
        let mut sum_random_single = 0.0;
        let mut sum_multi = 0.0;
        let mut sum_f1_target_binary = 0.0;
        let mut sum_f1_multi = 0.0;

        for trial in 0..n_trials {
            let mut rng = Rng::new(seed_base + (idx as u64) * 1000 + trial as u64);
            // Random-direction shift (companion script 01_binary_projection.py)
            let ds_rand = generate_gaussian_pair(&mut rng, n_dims, n_per_class, separation, false);
            let n_check = n_dims.min(20);
            let mut best_fixed = 0.0_f64;
            let mut best_signed = 0.0_f64;
            for feat in 0..n_check {
                let (af, asig) = single_feature_binary_accuracy(&ds_rand, feat, 0.0);
                best_fixed = best_fixed.max(af);
                best_signed = best_signed.max(asig);
            }
            let (_, rand_single_0) = single_feature_binary_accuracy(&ds_rand, 0, 0.0);
            let multi_acc = logistic_regression_cv5(&ds_rand, 1.0);

            sum_best_fixed += best_fixed;
            sum_best_signed += best_signed;
            sum_random_single += rand_single_0;
            sum_multi += multi_acc;

            // F1 counterexample: same dimension n_dims, same Euclidean separation,
            // target aligned on feature 0 with (n_dims - 1) independent nuisance coords.
            let ds_f1 = generate_gaussian_pair(&mut rng, n_dims, n_per_class, separation, true);
            let (f1_bin, _) = single_feature_binary_accuracy(&ds_f1, 0, 0.0);
            let f1_multi = logistic_regression_cv5(&ds_f1, 1.0);
            sum_f1_target_binary += f1_bin;
            sum_f1_multi += f1_multi;
        }

        let nt = n_trials as f64;
        let rms_single_bayes = norm_cdf(0.5 * separation / (n_dims as f64).sqrt());
        let eq1_k10 = 10.0_f64.powf(-(n_dims as f64));
        let f1_entropy_frac = 1.0 / ((n_dims as f64) * 10.0_f64.log2());

        rows.push(format!(
            "    {{\"n_dims\": {}, \"random_dir_best_binary_fixed_mean\": {}, \"random_dir_best_binary_signed_mean\": {}, \"random_dir_single_coord0_mean\": {}, \"random_dir_rms_single_bayes\": {}, \"random_dir_multivariate_cv5_mean\": {}, \"f1_aligned_binary_coord0_mean\": {}, \"f1_aligned_multivariate_cv5_mean\": {}, \"eq1_k10_state_fraction\": {}, \"f1_k10_entropy_fraction\": {}}}",
            n_dims,
            fmt_f64(sum_best_fixed / nt),
            fmt_f64(sum_best_signed / nt),
            fmt_f64(sum_random_single / nt),
            fmt_f64(rms_single_bayes),
            fmt_f64(sum_multi / nt),
            fmt_f64(sum_f1_target_binary / nt),
            fmt_f64(sum_f1_multi / nt),
            fmt_f64(eq1_k10),
            fmt_f64(f1_entropy_frac),
        ));
    }

    format!(
        "{{\n  \"assay\": \"binary_projection\",\n  \"seed_base\": {},\n  \"n_per_class\": {},\n  \"separation\": {},\n  \"n_trials\": {},\n  \"theoretical_full_bayes_accuracy\": {},\n  \"by_dimension\": [\n{}\n  ]\n}}\n",
        seed_base,
        n_per_class,
        fmt_f64(separation),
        n_trials,
        fmt_f64(bayes_full),
        rows.join(",\n"),
    )
}
