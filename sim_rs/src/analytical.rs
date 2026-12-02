/// Assay 1: Exact analytical constants, energy scales, Johnson–Nyquist noise check,
/// Eq. (1) vs F1 entropy-fraction comparison, and Eq. (5) specification bit scaling.
use crate::stats::fmt_f64;

pub const K_B_SI: f64 = 1.380_649e-23; // Exact SI 2019 (J/K)
pub const T_PHYS_K: f64 = 310.0; // Physiological temperature (§3.3)
pub const HBAR_SI: f64 = 1.054_571_817e-34; // Reduced Planck constant (J*s)

pub fn landauer_energy(temp_k: f64) -> f64 {
    K_B_SI * temp_k * std::f64::consts::LN_2
}

pub fn johnson_nyquist_vrms(temp_k: f64, resistance_ohm: f64, bandwidth_hz: f64) -> f64 {
    (4.0 * K_B_SI * temp_k * resistance_ohm * bandwidth_hz).sqrt()
}

pub fn run_json() -> String {
    let kt = K_B_SI * T_PHYS_K;
    let e_landauer = landauer_energy(T_PHYS_K);
    let e_landauer_pub = 3.0e-21;
    let e_atp = 5.0e-20;
    let e_vesicle = 1.0e-19;
    let e_photo_coh = 1.0e-21;
    let e_win_lo = 1.0e-22;
    let e_win_hi = 3.0e-21;

    let atp_ratio_exact = e_atp / e_landauer;
    let atp_ratio_pub_el = e_atp / e_landauer_pub;
    let vesicle_ratio_exact = e_vesicle / e_landauer;
    let coh_ratio_exact = e_photo_coh / e_landauer;

    // Johnson-Nyquist thermal voltage noise V_rms = sqrt(4 k_B T R Δf)
    // Typical cortical neuron input resistance: 10 MΩ - 100 MΩ, bandwidth 1 kHz.
    let v_1mohm_100hz = johnson_nyquist_vrms(T_PHYS_K, 1.0e6, 100.0);
    let v_10mohm_1khz = johnson_nyquist_vrms(T_PHYS_K, 1.0e7, 1000.0);
    let v_100mohm_1khz = johnson_nyquist_vrms(T_PHYS_K, 1.0e8, 1000.0);
    let r_df_for_1e_10v = (1.0e-10_f64).powi(2) / (4.0 * kt);

    // Eq. (1) vs F1 entropy-fraction table at k = 10
    let k: u64 = 10;
    let dims = [2_u64, 5, 10, 20, 50, 100, 200];
    let mut eq1_rows = Vec::new();
    for &n in &dims {
        let log10_eq1 = -(n as f64) * (k as f64).log10();
        let eq1_val = (10.0_f64).powf(log10_eq1); // exact for n <= 200 in f64
        let h_bits = (n as f64) * (k as f64).log2();
        let f1_entropy_bound = 1.0 / h_bits;
        let log10_gap = f1_entropy_bound.log10() - log10_eq1;
        eq1_rows.push(format!(
            "    {{\"n\": {}, \"k\": {}, \"eq1_state_fraction\": {}, \"eq1_log10\": {}, \"microstate_entropy_bits\": {}, \"f1_max_entropy_fraction\": {}, \"log10_f1_over_eq1\": {}}}",
            n,
            k,
            fmt_f64(eq1_val),
            fmt_f64(log10_eq1),
            fmt_f64(h_bits),
            fmt_f64(f1_entropy_bound),
            fmt_f64(log10_gap),
        ));
    }

    // Eq. (5) specification bits I_required = n log2(L/dx) and §4.2 Remark erasure cost
    let mut eq5_rows = Vec::new();
    for &(n, l_over_dx) in &[
        (10_u64, 10.0_f64),
        (100, 10.0),
        (100, 1000.0),
        (1000, 1000.0),
    ] {
        let bits = (n as f64) * l_over_dx.log2();
        let e_min_j = bits * e_landauer;
        eq5_rows.push(format!(
            "    {{\"n\": {}, \"L_over_dx\": {}, \"I_required_bits\": {}, \"E_min_if_all_erased_J\": {}}}",
            n,
            fmt_f64(l_over_dx),
            fmt_f64(bits),
            fmt_f64(e_min_j),
        ));
    }

    format!(
        "{{\n  \"assay\": \"analytical_scales\",\n  \"paper\": \"BioSystems 258 (2025) 105608\",\n  \"physical_constants\": {{\n    \"k_B_J_per_K\": {},\n    \"hbar_J_s\": {},\n    \"T_phys_K\": {},\n    \"k_B_T_J\": {},\n    \"E_Landauer_exact_J\": {},\n    \"E_Landauer_published_J\": {},\n    \"E_Landauer_pub_rel_diff\": {},\n    \"E_ATP_J\": {},\n    \"E_ATP_over_E_Landauer_exact\": {},\n    \"E_ATP_over_E_Landauer_pub\": {},\n    \"E_ATP_ratio_published\": 17,\n    \"E_vesicle_J\": {},\n    \"E_vesicle_over_E_Landauer_exact\": {},\n    \"E_photo_coherence_J\": {},\n    \"E_photo_coherence_over_E_Landauer_exact\": {},\n    \"sub_landauer_window_lo_J\": {},\n    \"sub_landauer_window_hi_J\": {}\n  }},\n  \"johnson_nyquist_check_sec6_1\": {{\n    \"published_voltage_noise_V\": 1.0e-10,\n    \"V_rms_1MOhm_100Hz_V\": {},\n    \"V_rms_10MOhm_1kHz_V\": {},\n    \"V_rms_100MOhm_1kHz_V\": {},\n    \"implied_R_times_df_for_1e_10V_Ohm_Hz\": {}\n  }},\n  \"eq1_vs_f1_table\": [\n{}\n  ],\n  \"eq5_specification_bits\": [\n{}\n  ]\n}}\n",
        fmt_f64(K_B_SI),
        fmt_f64(HBAR_SI),
        fmt_f64(T_PHYS_K),
        fmt_f64(kt),
        fmt_f64(e_landauer),
        fmt_f64(e_landauer_pub),
        fmt_f64((e_landauer_pub - e_landauer) / e_landauer),
        fmt_f64(e_atp),
        fmt_f64(atp_ratio_exact),
        fmt_f64(atp_ratio_pub_el),
        fmt_f64(e_vesicle),
        fmt_f64(vesicle_ratio_exact),
        fmt_f64(e_photo_coh),
        fmt_f64(coh_ratio_exact),
        fmt_f64(e_win_lo),
        fmt_f64(e_win_hi),
        fmt_f64(v_1mohm_100hz),
        fmt_f64(v_10mohm_1khz),
        fmt_f64(v_100mohm_1khz),
        fmt_f64(r_df_for_1e_10v),
        eq1_rows.join(",\n"),
        eq5_rows.join(",\n"),
    )
}
