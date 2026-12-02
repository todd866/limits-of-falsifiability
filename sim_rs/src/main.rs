mod analytical;
mod binary_projection;
mod predictability_horizon;
mod rng;
mod scale_dependent;
mod stats;
mod stochastic_resonance;

use std::env;
use std::fs;
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "Usage: {} <analytical|binary_projection|stochastic_resonance|predictability_horizon|scale_dependent|all> [out=DIR]",
            args[0]
        );
        std::process::exit(1);
    }

    let assay = args[1].as_str();
    let mut out_dir = PathBuf::from("../results");
    for arg in args.iter().skip(2) {
        if let Some(dir) = arg.strip_prefix("out=") {
            out_dir = PathBuf::from(dir);
        }
    }
    fs::create_dir_all(&out_dir).expect("create output directory");

    let run_one = |name: &str| {
        let (filename, payload) = match name {
            "analytical" => ("analytical_scales.json", analytical::run_json()),
            "binary_projection" => ("binary_projection.json", binary_projection::run_json()),
            "stochastic_resonance" => (
                "stochastic_resonance.json",
                stochastic_resonance::run_json(),
            ),
            "predictability_horizon" => (
                "predictability_horizon.json",
                predictability_horizon::run_json(),
            ),
            "scale_dependent" => ("scale_dependent.json", scale_dependent::run_json()),
            other => {
                eprintln!("Unknown assay: {other}");
                std::process::exit(1);
            }
        };
        let path = out_dir.join(filename);
        fs::write(&path, payload).expect("write json output");
        println!("wrote {}", path.display());
    };

    if assay == "all" {
        for name in [
            "analytical",
            "binary_projection",
            "stochastic_resonance",
            "predictability_horizon",
            "scale_dependent",
        ] {
            run_one(name);
        }
    } else {
        run_one(assay);
    }
}

/// Engine-only unit tests: exact replay from a seed, finite outputs, conservation / mathematical
/// identities of the engine primitives. Never asserts the paper's thesis.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use crate::stats::{betainc, f_pvalue_upper, norm_cdf, ols_fit, solve_linear, t_pvalue_two_sided};

    #[test]
    fn rng_exact_replay_and_bounds() {
        let mut r1 = Rng::new(12345);
        let mut r2 = Rng::new(12345);
        for _ in 0..1000 {
            assert_eq!(r1.next_u64(), r2.next_u64());
        }
        let mut r3 = Rng::new(999);
        for _ in 0..1000 {
            let u = r3.next_f64();
            assert!(u.is_finite() && (0.0..1.0).contains(&u));
            let g = r3.normal();
            assert!(g.is_finite());
        }
    }

    #[test]
    fn ols_recovers_exact_line() {
        let xs = [1.0, 2.0, 3.0, 4.0, 5.0];
        let ys: Vec<f64> = xs.iter().map(|&x| 2.5 * x - 1.25).collect();
        let fit = ols_fit(&xs, &ys);
        assert!((fit.slope - 2.5).abs() < 1e-12);
        assert!((fit.intercept - (-1.25)).abs() < 1e-12);
        assert!((fit.r2 - 1.0).abs() < 1e-12);
        assert_eq!(fit.n, 5);
    }

    #[test]
    fn special_functions_identities() {
        // Incomplete beta endpoints & symmetry: I_x(a, b) + I_{1-x}(b, a) = 1
        assert_eq!(betainc(2.0, 3.0, 0.0), 0.0);
        assert_eq!(betainc(2.0, 3.0, 1.0), 1.0);
        let lhs = betainc(2.5, 4.0, 0.35) + betainc(4.0, 2.5, 0.65);
        assert!((lhs - 1.0).abs() < 1e-10);

        // Student's t with df = 1 (Cauchy): P(|T| >= 1) = 0.5
        let p_cauchy = t_pvalue_two_sided(1.0, 1.0);
        assert!((p_cauchy - 0.5).abs() < 1e-9);

        // Student's t at t = 0 is always 1.0
        assert!((t_pvalue_two_sided(0.0, 10.0) - 1.0).abs() < 1e-12);

        // F(2, 2): survival function is 1 / (1 + f), so P(F >= 3) = 0.25
        let p_f22 = f_pvalue_upper(3.0, 2.0, 2.0);
        assert!((p_f22 - 0.25).abs() < 1e-9);

        // Normal CDF symmetry: Phi(0) = 0.5, Phi(x) + Phi(-x) = 1
        assert!((norm_cdf(0.0) - 0.5).abs() < 1e-7);
        assert!((norm_cdf(1.5) + norm_cdf(-1.5) - 1.0).abs() < 1e-7);
    }

    #[test]
    fn linear_solver_exact_residual() {
        let a = vec![
            vec![4.0, 1.0, -1.0],
            vec![1.0, 3.0, 0.5],
            vec![-1.0, 0.5, 5.0],
        ];
        let b = vec![1.0, -2.0, 3.0];
        let x = solve_linear(a.clone(), b.clone()).expect("non-singular solve");
        for i in 0..3 {
            let ax: f64 = (0..3).map(|j| a[i][j] * x[j]).sum();
            assert!((ax - b[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn parseval_matches_direct_dft_conservation() {
        // Engine conservation check: Parseval-based spectral SNR must match brute-force DFT exactly.
        let m = 128usize;
        let sig_bin = 4usize;
        let mut rng = Rng::new(777);
        let mut sig = vec![0.0; m];
        let mut y = vec![0.0; m];
        for t in 0..m {
            sig[t] = (2.0 * std::f64::consts::PI * (sig_bin as f64) * (t as f64) / (m as f64)).sin();
            y[t] = 0.4 * sig[t] + 0.3 * rng.normal();
        }

        // Brute-force DFT power over k = 1 .. m/2 - 1
        let mut powers = vec![0.0; m / 2];
        for k in 1..(m / 2) {
            let mut re = 0.0;
            let mut im = 0.0;
            for t in 0..m {
                let ang = 2.0 * std::f64::consts::PI * (k as f64) * (t as f64) / (m as f64);
                re += y[t] * ang.cos();
                im -= y[t] * ang.sin();
            }
            powers[k] = re * re + im * im;
        }
        let sig_p = powers[sig_bin];
        let tot_p: f64 = powers.iter().skip(1).sum();
        let dft_power_snr = sig_p / (tot_p - sig_p);

        let fast = stochastic_resonance::parseval_spectral_snr(&y, sig_bin, &sig);
        assert!(fast.power_snr.is_finite() && fast.amplitude_snr.is_finite());
        assert!((fast.power_snr - dft_power_snr).abs() < 1e-9 * dft_power_snr.max(1.0));
        assert!((fast.amplitude_snr * fast.amplitude_snr - fast.power_snr).abs() < 1e-11);
    }

    #[test]
    fn logistic_map_stays_in_unit_interval_and_replays() {
        let mut x = 0.37;
        for _ in 0..5000 {
            x = predictability_horizon::logistic_map(x, 3.9);
            assert!(x.is_finite() && (0.0..=1.0).contains(&x));
        }
        let l1 = predictability_horizon::compute_lyapunov(3.9, 500, 2000);
        let l2 = predictability_horizon::compute_lyapunov(3.9, 500, 2000);
        assert_eq!(l1, l2);
        assert!(l1.is_finite());
        // Zero initial separation never diverges
        assert_eq!(
            predictability_horizon::divergence_time(0.5, 0.0, 1e-6, 3.9, 200),
            200
        );
    }

    #[test]
    fn population_sr_zero_noise_below_threshold_is_zero_and_replays() {
        let sig = vec![0.3; 100];
        let mut r1 = Rng::new(42);
        let y_zero = stochastic_resonance::simulate_population(&mut r1, &sig, 10, 0.0, 1.0);
        assert!(y_zero.iter().all(|&v| v == 0.0));

        let mut r2 = Rng::new(42);
        let mut r3 = Rng::new(42);
        let a = stochastic_resonance::simulate_population(&mut r2, &sig, 5, 0.8, 1.0);
        let b = stochastic_resonance::simulate_population(&mut r3, &sig, 5, 0.8, 1.0);
        assert_eq!(a, b);
        assert!(a.iter().all(|&v| v.is_finite() && (0.0..=1.0).contains(&v)));
    }

    #[test]
    fn binary_projection_and_scale_dependent_replay_and_bounds() {
        let mut r1 = Rng::new(101);
        let mut r2 = Rng::new(101);
        let ds1 = binary_projection::generate_gaussian_pair(&mut r1, 5, 50, 1.0, false);
        let ds2 = binary_projection::generate_gaussian_pair(&mut r2, 5, 50, 1.0, false);
        assert_eq!(ds1.x_a, ds2.x_a);
        assert_eq!(ds1.x_b, ds2.x_b);
        let (af, asig) = binary_projection::single_feature_binary_accuracy(&ds1, 0, 0.0);
        assert!((0.0..=1.0).contains(&af) && (0.5..=1.0).contains(&asig));
        let cv = binary_projection::logistic_regression_cv5(&ds1, 1.0);
        assert!(cv.is_finite() && (0.0..=1.0).contains(&cv));

        // Analytical physical invariants: positive Landauer & Johnson-Nyquist
        let el = analytical::landauer_energy(310.0);
        assert!(el.is_finite() && el > 0.0);
        let v = analytical::johnson_nyquist_vrms(310.0, 1e6, 100.0);
        assert!(v.is_finite() && v > 0.0);
    }
}
