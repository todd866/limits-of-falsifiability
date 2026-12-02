/// Assay 3: Sub-Landauer patterns & suprathreshold stochastic resonance (Eqs. 8-9).
/// Reproduces `02_sub_landauer_sr.py` and CHANGELOG 2026-06-11:
/// explicitly computes BOTH power SNR (∝ N, as coded in `02_sub_landauer_sr.py`)
/// and amplitude SNR (∝ √N, as derived in Eq. 9 of the published paper),
/// plus the noise-intensity stochastic-resonance curve (Eq. 8).
use crate::rng::Rng;
use crate::stats::{fmt_f64, ols_fit};

pub struct SrMetrics {
    pub power_snr: f64,
    pub amplitude_snr: f64,
    pub eq9_corr_snr: f64,
    pub mean_firing_rate: f64,
    pub signal_bin_is_peak_in_low_band: bool,
}

/// Exact spectral power at bin `sig_bin` and total non-DC positive-frequency power via Parseval's
/// theorem for even-length real sequence `y`:
///   ∑_{k=1}^{M-1} |Y[k]|² = M ∑_{t=0}^{M-1} (y[t] - mean)²
///   ∑_{k=1}^{M/2 - 1} |Y[k]|² = 0.5 * (M ∑ (y[t] - mean)² - |Y[M/2]|²).
pub fn parseval_spectral_snr(y: &[f64], sig_bin: usize, signal: &[f64]) -> SrMetrics {
    let m = y.len();
    assert!(m >= 4 && m % 2 == 0);
    assert_eq!(signal.len(), m);
    let mf = m as f64;

    let mean_y = y.iter().sum::<f64>() / mf;
    let mut ss_y = 0.0;
    let mut nyquist_re = 0.0;
    for (t, &v) in y.iter().enumerate() {
        let d = v - mean_y;
        ss_y += d * d;
        nyquist_re += if t % 2 == 0 { d } else { -d };
    }

    // DFT power at a single integer bin k
    let bin_power = |k: usize| -> f64 {
        let omega = 2.0 * std::f64::consts::PI * (k as f64) / mf;
        let mut re = 0.0;
        let mut im = 0.0;
        for (t, &v) in y.iter().enumerate() {
            let ang = omega * (t as f64);
            let d = v - mean_y;
            re += d * ang.cos();
            im -= d * ang.sin();
        }
        re * re + im * im
    };

    let sig_power = bin_power(sig_bin);
    // Check low frequency bins 1..=50 to verify sig_bin is the peak
    let mut is_peak = true;
    let max_scan = 50.min(m / 2 - 1);
    for k in 1..=max_scan {
        if k != sig_bin && bin_power(k) > sig_power {
            is_peak = false;
            break;
        }
    }

    // Match `02_sub_landauer_sr.py`: `power[1:len(power)//2]` sums k = 1 .. M/2 - 1.
    let total_pos_power = 0.5 * (mf * ss_y - nyquist_re * nyquist_re).max(0.0);
    let noise_power = (total_pos_power - sig_power).max(0.0);
    let power_snr = if noise_power > 0.0 {
        sig_power / noise_power
    } else {
        0.0
    };
    let amplitude_snr = power_snr.sqrt();

    // Direct Eq. (9) empirical correlation-to-residual amplitude SNR on Y(t) vs s(t):
    // corr(Y, s) / sqrt(1 - corr(Y, s)^2) = cov(Y, s) / (std(s) * std_resid(Y)).
    // Note: on a pure sine s(t), this equals sqrt(2 * sig_power / (M * var_resid)) = sqrt(power_snr)
    // up to the Nyquist bin!
    let mean_s = signal.iter().sum::<f64>() / mf;
    let mut ss_s = 0.0;
    let mut cov_ys = 0.0;
    for (&yv, &sv) in y.iter().zip(signal.iter()) {
        let dy = yv - mean_y;
        let ds = sv - mean_s;
        ss_s += ds * ds;
        cov_ys += dy * ds;
    }
    let eq9_corr_snr = if ss_s > 0.0 && ss_y > 0.0 {
        let r = (cov_ys / (ss_s * ss_y).sqrt()).clamp(-0.999_999_999, 0.999_999_999);
        r.abs() / (1.0 - r * r).sqrt()
    } else {
        0.0
    };

    SrMetrics {
        power_snr,
        amplitude_snr,
        eq9_corr_snr,
        mean_firing_rate: mean_y,
        signal_bin_is_peak_in_low_band: is_peak,
    }
}

/// Simulate N independent threshold neurons receiving `signal` + N(0, noise_std^2), threshold `thr`.
pub fn simulate_population(
    rng: &mut Rng,
    signal: &[f64],
    n_units: usize,
    noise_std: f64,
    threshold: f64,
) -> Vec<f64> {
    let m = signal.len();
    let mut pop_sum = vec![0.0; m];
    for _ in 0..n_units {
        for t in 0..m {
            if signal[t] + rng.normal() * noise_std > threshold {
                pop_sum[t] += 1.0;
            }
        }
    }
    let inv_n = 1.0 / (n_units as f64);
    for v in &mut pop_sum {
        *v *= inv_n;
    }
    pop_sum
}

pub fn run_json() -> String {
    // Exact parameters from `02_sub_landauer_sr.py`:
    let duration_s = 10.0_f64;
    let dt = 0.001_f64;
    let n_steps = (duration_s / dt).round() as usize; // 10_000
    let sig_freq = 2.0_f64; // Hz -> exact DFT bin 20
    let sig_bin = (sig_freq * duration_s).round() as usize;
    let sig_amp = 0.3_f64; // sub-threshold vs threshold = 1.0
    let threshold = 1.0_f64;
    let noise_std = 0.8_f64;
    let pop_sizes = [1_usize, 5, 10, 25, 50, 100, 200, 500];
    let n_seeds = 5_usize;
    let seed_base: u64 = 0xB105_0002_0000_0042;

    let mut signal = vec![0.0; n_steps];
    for t in 0..n_steps {
        let time = (t as f64) * dt;
        signal[t] = sig_amp * (2.0 * std::f64::consts::PI * sig_freq * time).sin();
    }

    let mut pop_rows = Vec::new();
    let mut log_n = Vec::new();
    let mut log_pow = Vec::new();
    let mut log_amp = Vec::new();
    let mut log_eq9 = Vec::new();

    let mut pow_100 = 0.0;
    let mut pow_500 = 0.0;
    let mut amp_100 = 0.0;
    let mut amp_500 = 0.0;

    for (idx, &n_units) in pop_sizes.iter().enumerate() {
        let mut sum_pow = 0.0;
        let mut sum_amp = 0.0;
        let mut sum_eq9 = 0.0;
        let mut sum_rate = 0.0;
        let mut peak_hits = 0usize;

        for s in 0..n_seeds {
            let mut rng = Rng::new(seed_base + (idx as u64) * 100 + s as u64);
            let y = simulate_population(&mut rng, &signal, n_units, noise_std, threshold);
            let m = parseval_spectral_snr(&y, sig_bin, &signal);
            sum_pow += m.power_snr;
            sum_amp += m.amplitude_snr;
            sum_eq9 += m.eq9_corr_snr;
            sum_rate += m.mean_firing_rate;
            if m.signal_bin_is_peak_in_low_band {
                peak_hits += 1;
            }
        }
        let nf = n_seeds as f64;
        let mean_pow = sum_pow / nf;
        let mean_amp = sum_amp / nf;
        let mean_eq9 = sum_eq9 / nf;
        let mean_rate = sum_rate / nf;

        log_n.push((n_units as f64).ln());
        log_pow.push(mean_pow.ln());
        log_amp.push(mean_amp.ln());
        log_eq9.push(mean_eq9.ln());

        if n_units == 100 {
            pow_100 = mean_pow;
            amp_100 = mean_amp;
        }
        if n_units == 500 {
            pow_500 = mean_pow;
            amp_500 = mean_amp;
        }

        pop_rows.push(format!(
            "    {{\"N\": {}, \"power_snr_mean\": {}, \"amplitude_snr_mean\": {}, \"eq9_corr_snr_mean\": {}, \"mean_firing_rate\": {}, \"peak_bin_match_frac\": {}}}",
            n_units,
            fmt_f64(mean_pow),
            fmt_f64(mean_amp),
            fmt_f64(mean_eq9),
            fmt_f64(mean_rate),
            fmt_f64((peak_hits as f64) / nf),
        ));
    }

    let fit_pow = ols_fit(&log_n, &log_pow);
    let fit_amp = ols_fit(&log_n, &log_amp);
    let fit_eq9 = ols_fit(&log_n, &log_eq9);

    // Eq. (8) noise-sweep stochastic resonance curve at N = 100
    let sigmas = [0.0_f64, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0];
    let mut noise_rows = Vec::new();
    let mut opt_sigma = 0.0;
    let mut opt_amp_snr = -1.0;
    for (idx, &sigma) in sigmas.iter().enumerate() {
        let mut rng = Rng::new(seed_base + 50_000 + idx as u64);
        let y = simulate_population(&mut rng, &signal, 100, sigma, threshold);
        let m = parseval_spectral_snr(&y, sig_bin, &signal);
        if m.amplitude_snr > opt_amp_snr {
            opt_amp_snr = m.amplitude_snr;
            opt_sigma = sigma;
        }
        noise_rows.push(format!(
            "    {{\"noise_std\": {}, \"power_snr\": {}, \"amplitude_snr\": {}, \"mean_firing_rate\": {}}}",
            fmt_f64(sigma),
            fmt_f64(m.power_snr),
            fmt_f64(m.amplitude_snr),
            fmt_f64(m.mean_firing_rate),
        ));
    }

    format!(
        "{{\n  \"assay\": \"stochastic_resonance\",\n  \"seed_base\": {},\n  \"params\": {{\n    \"duration_s\": {},\n    \"dt_s\": {},\n    \"n_steps\": {},\n    \"signal_freq_hz\": {},\n    \"signal_bin\": {},\n    \"signal_amplitude\": {},\n    \"threshold\": {},\n    \"noise_std\": {},\n    \"n_seeds\": {}\n  }},\n  \"scaling_fits\": {{\n    \"power_snr_loglog_exponent\": {},\n    \"power_snr_loglog_r2\": {},\n    \"amplitude_snr_loglog_exponent\": {},\n    \"amplitude_snr_loglog_r2\": {},\n    \"eq9_corr_snr_loglog_exponent\": {},\n    \"eq9_corr_snr_loglog_r2\": {},\n    \"ratio_N500_to_N100_power_snr\": {},\n    \"ratio_N500_to_N100_amplitude_snr\": {},\n    \"theoretical_sqrt5\": {},\n    \"changelog_2026_06_11_v1_power_snr_N100\": 30.0,\n    \"changelog_2026_06_11_v1_power_snr_N500\": 135.0,\n    \"rust_power_snr_N100\": {},\n    \"rust_power_snr_N500\": {},\n    \"rust_amplitude_snr_N100\": {},\n    \"rust_amplitude_snr_N500\": {}\n  }},\n  \"by_population_size\": [\n{}\n  ],\n  \"noise_sweep_N100\": {{\n    \"optimal_noise_std\": {},\n    \"optimal_amplitude_snr\": {},\n    \"curve\": [\n{}\n    ]\n  }}\n}}\n",
        seed_base,
        fmt_f64(duration_s),
        fmt_f64(dt),
        n_steps,
        fmt_f64(sig_freq),
        sig_bin,
        fmt_f64(sig_amp),
        fmt_f64(threshold),
        fmt_f64(noise_std),
        n_seeds,
        fmt_f64(fit_pow.slope),
        fmt_f64(fit_pow.r2),
        fmt_f64(fit_amp.slope),
        fmt_f64(fit_amp.r2),
        fmt_f64(fit_eq9.slope),
        fmt_f64(fit_eq9.r2),
        fmt_f64(pow_500 / pow_100),
        fmt_f64(amp_500 / amp_100),
        fmt_f64(5.0_f64.sqrt()),
        fmt_f64(pow_100),
        fmt_f64(pow_500),
        fmt_f64(amp_100),
        fmt_f64(amp_500),
        pop_rows.join(",\n"),
        fmt_f64(opt_sigma),
        fmt_f64(opt_amp_snr),
        noise_rows.join(",\n"),
    )
}
