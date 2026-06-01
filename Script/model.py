"""
model.py — Core V mass balance equations following Kunert & Kendall 
(2023, Nat. Commun.) which extends the framework of 
Reinhard et al. (2013, PNAS).

All equation references (S2–S8) are from Kunert et al. (2023) Supplementary 
Information.
"""

import numpy as np
import pandas as pd

import params

# ---------------------------------------------------------------------------
# Hypsometric curve I/O
# ---------------------------------------------------------------------------

def load_hypsometric_data(csv_path):
    """
    Read water-depth and cumulative seafloor area from the Kunert spreadsheet.

    The first column is absolute water depth Z (m); the second column is the
    ETOPO-derived cumulative seafloor area above that depth (cm²).  Row 0 of
    the data (Z = 0, area = 0) is dropped because no euxinic area means the
    downstream equations are singular.

    Returns
    -------
    Z_m : ndarray, shape (N,)
        Water depth [m], strictly positive, monotonically increasing.
    area_cm2 : ndarray, shape (N,)
        Cumulative seafloor area shallower than Z [cm²].
    """
    df = pd.read_csv(csv_path, header=0)
    Z_m = df.iloc[:, 0].values.astype(float)
    area_cm2 = df.iloc[:, 1].values.astype(float)

    # Drop the Z = 0 row (zero euxinic area → singular)
    mask = Z_m > 0
    return Z_m[mask], area_cm2[mask]


# ---------------------------------------------------------------------------
# Middelburg (1997) organic-carbon flux — Eq. S4
# ---------------------------------------------------------------------------

def b_corg_middelburg(Z_m):
    """
    Benthic organic-carbon flux as a function of water depth.

    Eq. S4 (Kunert et al. 2023):
        b_Corg(z) = A × exp(−k × z)

    Parameters
    ----------
    Z_m : array-like
        Water depth [m].

    Returns
    -------
    b_corg : ndarray
        Organic-carbon flux in implicit units consistent with params.r_Mo
        calibration (see note in params.py).
    """
    return params.middelburg_A * np.exp(-params.middelburg_k * np.asarray(Z_m))

# ---------------------------------------------------------------------------
# Cumulative F_Corg integration — Eq. S5
# ---------------------------------------------------------------------------

def cumulative_fcorg(Z_m, area_cm2):
    """
    Cumulative organic-carbon flux integrated from the surface to each depth.

    Eq. S5 (Kunert et al. 2023) uses the trapezoidal rule over the
    depth–area (hypsometric) curve:
        F_Corg(A_i) = F_Corg(A_{i-1}) + 0.5 × (b_i + b_{i-1}) × (A_i − A_{i-1})

    Parameters
    ----------
    Z_m : ndarray, shape (N,)
        Water depth [m].
    area_cm2 : ndarray, shape (N,)
        Cumulative seafloor area above each depth [cm²].

    Returns
    -------
    F_corg : ndarray, shape (N,)
        Cumulative organic-carbon flux [same units as b_Corg × cm²].
    """
    b = b_corg_middelburg(Z_m)
    # Prepend (area=0, b_corg=b_surface) so the first trapezoid is well-defined.
    area_ext = np.concatenate([[0.0], area_cm2])
    b_ext = np.concatenate([[b[0]], b])
    dA = np.diff(area_ext)           # incremental area at each depth step
    b_avg = 0.5 * (b_ext[:-1] + b_ext[1:])
    return np.cumsum(b_avg * dA)

# ===========================================================================
# V model — anoxic-area-sensitive, µg/cm²/yr units, no intermediate area
#
# Sources: Nielsen (2020, Cambridge Elements, DOI:10.1017/9781108863438);
#          Wu et al. (2019, GCA 244:403–415, DOI:10.1016/j.gca.2018.10.010)
# V behaves like Re/Cr: burial requires only low O₂ (< ~10 µM), not free H₂S.
# The variable knob is A_anoxic (not A_euxinic as for Mo).
# Hydrothermal sink (60 Mmol/yr) is handled as a fixed correction to F_in_V.
# ===========================================================================


# ---------------------------------------------------------------------------
# Eq. S2 — Oxic area (V version: no intermediate area)
# ---------------------------------------------------------------------------

def compute_aoxic_V(A_anoxic_cm2):
    """
    Eq. S2 for V: A_oxic = A_total − A_anoxic.

    V has no significant intermediate (suboxic) sink (Nielsen 2020), so
    A_intermediate_V_cm2 = 0 and the oxic area fills the remainder.
    """
    return params.A_total_cm2 - params.A_intermediate_V_cm2 - A_anoxic_cm2

# ---------------------------------------------------------------------------
# Eq. S3 — Revised steady-state anoxic burial rate (V)
# ---------------------------------------------------------------------------

def compute_b_prime_anoxic_V(A_anoxic_cm2, Friv='default'):
    """
    Eq. S3 for V: b'_anoxic = b^M_anoxic × (F_in_V / Σ[A_x × b_x]).

    All burial rates in µg cm⁻² yr⁻¹; F_in_V in mol yr⁻¹.
    Unit conversion: divide µg total flux by (MM_V [g mol⁻¹] × 1e6 µg g⁻¹).

    Returns
    -------
    b_prime : float or ndarray  [µg cm⁻² yr⁻¹]
    """
    A_oxic = compute_aoxic_V(A_anoxic_cm2)
    # Total sedimentary removal flux in µg yr⁻¹
    sum_Axbx_ug = (
        A_oxic                          * params.b_V_oxic
        + params.A_intermediate_V_cm2   * params.b_V_intermediate
        + A_anoxic_cm2                  * params.b_V_anoxic
    )
    # Convert to mol yr⁻¹: 1 g = 1e6 µg; MM_V in g mol⁻¹
    sum_Axbx_mol = sum_Axbx_ug / (params.MM_V * 1e6)

    if Friv == 'default': 
        riverine_multiplier = params.riverine_multiplier
    else:
        riverine_multiplier = Friv

    effective_Fin = params.F_in_V * riverine_multiplier
    return params.b_V_anoxic * (effective_Fin / sum_Axbx_mol)


# ---------------------------------------------------------------------------
# r_V calibration helper
# ---------------------------------------------------------------------------

def calibrate_r_V(Z_m, area_cm2):
    """
    Compute r_V so that b^C_a = b^M_anoxic at the modern V anoxic area.

    Calibration equation (from Eq. S6 solved at modern conditions):
        r_V = b_V_anoxic × A_anoxic_V_modern / (F_corg_modern × MM_V)

    Uses the ETOPO hypsometric curve to interpolate F_corg at the
    target modern anoxic area (params.A_anoxic_V_modern_cm2 = 7.64e15 cm²).

    Parameters
    ----------
    Z_m : ndarray  — water depth [m]
    area_cm2 : ndarray  — cumulative seafloor area above each depth [cm²]

    Returns
    -------
    r_v : float  — calibrated tunable ratio (dimensionless)
    A_v_modern : float  — actual hypsometric area used [cm²]
    F_corg_modern : float  — cumulative Corg flux at that area [implicit units]
    """
    # Compute cumulative Corg flux over the whole curve
    F_corg_all = cumulative_fcorg(Z_m, area_cm2)

    # Interpolate F_corg and the area label at the target modern V anoxic area.
    # The hypsometric curve has coarse spacing near 0.2% seafloor; interpolation
    # avoids sensitivity to the nearest-row choice.
    target = params.A_anoxic_V_modern_cm2
    F_corg_modern = np.interp(target, area_cm2, F_corg_all)
    A_v_modern = target  # by definition after interpolation

    # r_V so that b^C_a = b^M_anoxic at modern conditions
    r_v = params.b_V_anoxic * A_v_modern / (F_corg_modern * params.MM_V)
    return r_v, A_v_modern, F_corg_modern


# ---------------------------------------------------------------------------
# Eq. S6 — Organic-carbon-tuned burial rate (V)
# ---------------------------------------------------------------------------

def compute_b_corg_tuned_V(F_corg, A_anoxic_cm2):
    """
    Eq. S6 for V: b^C_a = r_V × (F_Corg / A_anoxic) × MM_V.

    r_V is calibrated so b^C_a = b^M_anoxic at modern V anoxic area (0.211%).
    MM_V (g mol⁻¹) carries the unit conversion embedded in the calibration.

    Returns
    -------
    b_corg_tuned : float or ndarray  [µg cm⁻² yr⁻¹]
    """
    return params.r_V * (F_corg / A_anoxic_cm2) * params.MM_V

# ---------------------------------------------------------------------------
# Eq. S7 — Scaled (offshore-corrected) burial rate (V)
# ---------------------------------------------------------------------------

def compute_b_scaled_V(b_prime, b_corg_tuned):
    """
    Eq. S7 for V: b_scaled = b'_anoxic × (b^M_anoxic / b^C_a).

    Returns
    -------
    b_scaled : float or ndarray  [µg cm⁻² yr⁻¹]
    """
    return b_prime * (params.b_V_anoxic / b_corg_tuned)


# ---------------------------------------------------------------------------
# Eq. S8 — Predicted authigenic V enrichment
# ---------------------------------------------------------------------------

def compute_v_auth(b_scaled, bmar):
    """
    Eq. S8 for V: [V]_auth = b_scaled / BMAR.

    Parameters
    ----------
    b_scaled : float or ndarray  [µg cm⁻² yr⁻¹]
    bmar : float  [g cm⁻² yr⁻¹]

    Returns
    -------
    V_auth : float or ndarray  [µg g⁻¹]
    """
    return b_scaled / bmar

# ---------------------------------------------------------------------------
# Top-level V model runner
# ---------------------------------------------------------------------------

def run_v_model(Z_m, area_cm2, Friv='default'):
    """
    Run the full V mass balance model over the hypsometric curve.

    V analog to run_re_model, with key differences:
    - Units: µg cm⁻² yr⁻¹ (not ng like Re)
    - No intermediate area (suboxic V burial negligible)
    - F_in_V includes hydrothermal correction (= rivers − 60 Mmol/yr)
    - Modern reference anoxic area: 0.211% of total seafloor (764,000 km²)

    Parameters
    ----------
    Z_m : ndarray, shape (N,)
        Water depth [m]; each row is the threshold depth up to which all
        seafloor is treated as anoxic.
    area_cm2 : ndarray, shape (N,)
        Cumulative seafloor area above each depth [cm²] = A_anoxic.

    Returns
    -------
    results : dict with keys:
        'aanoxic_frac'    : ndarray  — anoxic fraction of total seafloor [0–1]
        'v_auth_central'  : ndarray  — [V]_auth, BMAR = central [µg g⁻¹]
        'v_auth_bmar_max' : ndarray  — [V]_auth, BMAR = max (low enrichment) [µg g⁻¹]
        'v_auth_bmar_min' : ndarray  — [V]_auth, BMAR = min (high enrichment) [µg g⁻¹]
        'b_prime'         : ndarray  — revised burial rate b'_anoxic [µg cm⁻² yr⁻¹]
        'b_corg_tuned'    : ndarray  — carbon-tuned burial rate b^C_a [µg cm⁻² yr⁻¹]
        'b_scaled'        : ndarray  — offshore-scaled burial rate [µg cm⁻² yr⁻¹]
        'F_corg'          : ndarray  — cumulative Corg flux [implicit units]
    """
    A_anoxic = area_cm2

    aanoxic_frac = A_anoxic / params.A_total_cm2

    F_corg = cumulative_fcorg(Z_m, area_cm2)

    if Friv == 'default':
        b_prime = compute_b_prime_anoxic_V(A_anoxic)
    else:
        b_prime = compute_b_prime_anoxic_V(A_anoxic, Friv=Friv)    
    
    b_ct    = compute_b_corg_tuned_V(F_corg, A_anoxic)
    b_sc    = compute_b_scaled_V(b_prime, b_ct)

    v_central  = compute_v_auth(b_sc, params.BMAR_central)
    v_bmar_max = compute_v_auth(b_sc, params.BMAR_max)   # low enrichment
    v_bmar_min = compute_v_auth(b_sc, params.BMAR_min)   # high enrichment

    return {
        'aanoxic_frac':     aanoxic_frac,
        'v_auth_central':   v_central,
        'v_auth_bmar_max':  v_bmar_max,
        'v_auth_bmar_min':  v_bmar_min,
        'b_prime':          b_prime,
        'b_corg_tuned':     b_ct,
        'b_scaled':         b_sc,
        'F_corg':           F_corg,
    }

# ---------------------------------------------------------------------------
# Mass-conservation check (V)
# ---------------------------------------------------------------------------

def check_mass_balance_V(A_anoxic_cm2):
    """
    Verify that V removal fluxes balance input flux at steady state.

    Returns concentration ratio [V]_t / [V]_M = b'_anoxic / b^M_anoxic.
    Must be > 0 everywhere; should equal ~1 at modern anoxic fraction (0.211%).
    """
    b_prime = compute_b_prime_anoxic_V(A_anoxic_cm2)
    conc_ratio = b_prime / params.b_V_anoxic
    ok = np.all(conc_ratio > 0)
    return ok, conc_ratio

# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == '__main__':
    import os
    # -----------------------------------------------------------------------
    # V model calibration and spot-check
    # -----------------------------------------------------------------------
    hipso_csv = os.path.join(os.path.dirname(__file__), 'hipsometric.csv')
    Z_m, area_cm2 = load_hypsometric_data(hipso_csv)
    print("\n=== V Model — r_V calibration ===")
    r_v_computed, A_v_mod, F_corg_v_mod = calibrate_r_V(Z_m, area_cm2)
    print(f"  Modern V anoxic area target : {params.A_anoxic_V_modern_cm2:.4e} cm²")
    print(f"  Nearest hypsometric area    : {A_v_mod:.4e} cm²  "
          f"({A_v_mod / params.A_total_cm2 * 100:.4f}% of total)")
    print(f"  F_corg at modern V anoxic area: {F_corg_v_mod:.6e}")
    print(f"  r_V (computed)              : {r_v_computed:.6f}")
    print(f"  r_V (params.py)             : {params.r_V:.6f}")
    if abs(r_v_computed - params.r_V) / params.r_V > 1e-3:
        print("  WARNING: r_V mismatch > 0.1% — update params.r_V!")
    else:
        print("  r_V matches params.py to < 0.1% ✓")

    res_v = run_v_model(Z_m, area_cm2)

    ok_v, conc_ratio_v = check_mass_balance_V(area_cm2)
    print("\n=== V Model spot-check ===")
    print(f"Mass balance OK: {ok_v}")
    print(f"  [V]_t/[V]_M range: [{conc_ratio_v.min():.4f}, {conc_ratio_v.max():.4f}]")

    modern_idx_v = np.argmin(np.abs(res_v['aanoxic_frac'] -
                                    params.A_anoxic_V_modern_cm2 / params.A_total_cm2))
    print(f"\nAt modern V anoxic fraction ({res_v['aanoxic_frac'][modern_idx_v]*100:.4f}%):")
    print(f"  b'_anoxic   = {res_v['b_prime'][modern_idx_v]:.6f} µg/cm²/yr  (expect ≈ {params.b_V_anoxic:.4f})")
    print(f"  b^C_a       = {res_v['b_corg_tuned'][modern_idx_v]:.6f} µg/cm²/yr  (expect ≈ {params.b_V_anoxic:.4f})")
    print(f"  b_scaled    = {res_v['b_scaled'][modern_idx_v]:.6f} µg/cm²/yr")
    print(f"  [V]_auth (central BMAR) = {res_v['v_auth_central'][modern_idx_v]:.2f} µg/g")