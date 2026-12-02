/// Assay 4: Chaotic predictability horizon (Eqs. 3-4).
/// Reproduces `03_predictability_horizon.py` (logistic map r = 3.9):
/// Lyapunov exponent λ, empirical divergence times vs T_pred = (1/λ) ln(ε / δ_0),
/// OLS slope and R², and the quantitative precision horizon table.
use crate::rng::Rng;
use crate::stats::{fmt_f64, ols_fit};

#[inline]
pub fn logistic_map(x: f64, r: f64) -> f64 {
    r * x * (1.0 - x)
}

/// Numerical Lyapunov exponent λ = (1/n_iter) ∑ ln |r (1 - 2 x_i)| after `transient` steps.
pub fn compute_lyapunov(r: f64, transient: usize, n_iter: usize) -> f64 {
    let mut x = 0.5_f64;
    for _ in 0..transient {
        x = logistic_map(x, r);
    }
    let mut sum = 0.0_f64;
    for _ in 0..n_iter {
        let deriv = (r * (1.0 - 2.0 * x)).abs().max(1e-300);
        sum += deriv.ln();
        x = logistic_map(x, r);
    }
    sum / (n_iter as f64)
}

/// Iterations until |x_1(t) - x_2(t)| > epsilon, capped at `max_iter`.
pub fn divergence_time(x0: f64, delta0: f64, epsilon: f64, r: f64, max_iter: usize) -> usize {
    let mut x1 = x0;
    let mut x2 = x0 + delta0;
    for t in 0..max_iter {
        if (x1 - x2).abs() > epsilon {
            return t;
        }
        x1 = logistic_map(x1, r);
        x2 = logistic_map(x2, r);
    }
    max_iter
}

pub fn run_json() -> String {
    let r = 3.9_f64;
    let l_size = 1.0_f64;
    let seed_base: u64 = 0xB105_0003_0000_0042;

    let lambda_10k = compute_lyapunov(r, 1_000, 10_000);
    let lambda_100k = compute_lyapunov(r, 10_000, 100_000);
    let inv_lambda_theory = 1.0 / lambda_100k;

    let delta0_values = [1e-6_f64, 1e-10, 1e-14];
    let n_eps = 20_usize;
    let mut epsilons = Vec::with_capacity(n_eps);
    for i in 0..n_eps {
        let exp = -1.0 + (-12.0 - (-1.0)) * (i as f64) / ((n_eps - 1) as f64);
        epsilons.push(10.0_f64.powf(exp));
    }

    let n_ic = 200_usize;
    let max_iter = 1_000_usize;

    let mut all_ln_ratio = Vec::new();
    let mut all_t_emp = Vec::new();
    let mut delta_blocks = Vec::new();

    for (d_idx, &delta0) in delta0_values.iter().enumerate() {
        let mut rng = Rng::new(seed_base + (d_idx as u64) * 1000);
        let mut curve_rows = Vec::new();
        let mut d_ln_ratio = Vec::new();
        let mut d_t_emp = Vec::new();

        for &eps in &epsilons {
            let mut sum_t = 0.0;
            for _ in 0..n_ic {
                let x0 = 0.1 + 0.8 * rng.next_f64();
                sum_t += divergence_time(x0, delta0, eps, r, max_iter) as f64;
            }
            let mean_t = sum_t / (n_ic as f64);
            let t_theory = if eps > delta0 {
                (eps / delta0).ln() / lambda_100k
            } else {
                0.0
            };
            // Restrict OLS scaling fit to strictly non-saturated regime: delta0 * 10 <= eps <= 0.1
            if eps >= delta0 * 10.0 && eps <= 0.1 {
                let lr = (eps / delta0).ln();
                d_ln_ratio.push(lr);
                d_t_emp.push(mean_t);
                all_ln_ratio.push(lr);
                all_t_emp.push(mean_t);
            }
            curve_rows.push(format!(
                "        {{\"epsilon\": {}, \"empirical_mean_T\": {}, \"theory_T\": {}}}",
                fmt_f64(eps),
                fmt_f64(mean_t),
                fmt_f64(t_theory),
            ));
        }

        let fit = ols_fit(&d_ln_ratio, &d_t_emp);
        delta_blocks.push(format!(
            "    {{\n      \"delta0\": {},\n      \"ols_slope_T_vs_ln_eps_over_delta0\": {},\n      \"ols_implied_lambda\": {},\n      \"ols_intercept\": {},\n      \"ols_r2\": {},\n      \"n_fit_points\": {},\n      \"points\": [\n{}\n      ]\n    }}",
            fmt_f64(delta0),
            fmt_f64(fit.slope),
            fmt_f64(if fit.slope > 0.0 { 1.0 / fit.slope } else { 0.0 }),
            fmt_f64(fit.intercept),
            fmt_f64(fit.r2),
            fit.n,
            curve_rows.join(",\n"),
        ));
    }

    let pooled_fit = ols_fit(&all_ln_ratio, &all_t_emp);

    // Quantitative precision table matching `03_predictability_horizon.py`
    let precisions = [
        ("Classical (mm scale)", 1e-3_f64),
        ("Optical (um scale)", 1e-6),
        ("Molecular (nm scale)", 1e-9),
        ("Quantum limit (~hbar/dp)", 1e-15),
    ];
    let mut prec_rows = Vec::new();
    for &(label, dx) in &precisions {
        let t_pred_100k = (l_size / dx).ln() / lambda_100k;
        let t_pred_05 = (l_size / dx).ln() / 0.5;
        prec_rows.push(format!(
            "    {{\"label\": \"{}\", \"dx\": {}, \"T_pred_exact_lambda\": {}, \"T_pred_at_lambda_0p5\": {}}}",
            label,
            fmt_f64(dx),
            fmt_f64(t_pred_100k),
            fmt_f64(t_pred_05),
        ));
    }

    let heisenberg_factor2_shift = std::f64::consts::LN_2 / lambda_100k;

    format!(
        "{{\n  \"assay\": \"predictability_horizon\",\n  \"seed_base\": {},\n  \"logistic_r\": {},\n  \"L\": {},\n  \"lyapunov_10k\": {},\n  \"lyapunov_100k\": {},\n  \"companion_stated_lambda\": 0.5,\n  \"theory_inv_lambda\": {},\n  \"heisenberg_factor2_shift_iters\": {},\n  \"pooled_ols_fit\": {{\n    \"slope_T_vs_ln_ratio\": {},\n    \"implied_lambda\": {},\n    \"intercept\": {},\n    \"r2\": {},\n    \"n_points\": {}\n  }},\n  \"by_delta0\": [\n{}\n  ],\n  \"precision_table\": [\n{}\n  ]\n}}\n",
        seed_base,
        fmt_f64(r),
        fmt_f64(l_size),
        fmt_f64(lambda_10k),
        fmt_f64(lambda_100k),
        fmt_f64(inv_lambda_theory),
        fmt_f64(heisenberg_factor2_shift),
        fmt_f64(pooled_fit.slope),
        fmt_f64(if pooled_fit.slope > 0.0 {
            1.0 / pooled_fit.slope
        } else {
            0.0
        }),
        fmt_f64(pooled_fit.intercept),
        fmt_f64(pooled_fit.r2),
        pooled_fit.n,
        delta_blocks.join(",\n"),
        prec_rows.join(",\n"),
    )
}
