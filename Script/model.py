"""
model.py — Core V mass balance equations following Kunert & Kendall 
(2023, Nat. Commun.) which extends the framework of 
Reinhard et al. (2013, PNAS).

All equation references (S2–S8) are from Kunert et al. (2023) Supplementary 
Information.

Total seafloor area: every function that needs it takes an optional
`A_total_cm2` argument. If omitted (None), params.A_total_cm2 (modern) is
used, so modern runs behave exactly as before. For paleo hypsometric curves,
pass the curve's own total, e.g. A_total_cm2=area_cm2.max().
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import params


def _resolve_A_total(A_total_cm2):
    """Return the total seafloor area to use: explicit value or modern default."""
    return params.A_total_cm2 if A_total_cm2 is None else A_total_cm2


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

def compute_aoxic_V(A_anoxic_cm2, A_total_cm2=None):
    """
    Eq. S2 for V: A_oxic = A_total − A_anoxic.

    V has no significant intermediate (suboxic) sink (Nielsen 2020), so
    A_intermediate_V_cm2 = 0 and the oxic area fills the remainder.

    A_total_cm2 : float, optional
        Total seafloor area [cm²]. Defaults to params.A_total_cm2 (modern).
    """
    A_total = _resolve_A_total(A_total_cm2)
    return A_total - params.A_intermediate_V_cm2 - A_anoxic_cm2

# ---------------------------------------------------------------------------
# Eq. S3 — Revised steady-state anoxic burial rate (V)
# ---------------------------------------------------------------------------

def compute_b_prime_anoxic_V(A_anoxic_cm2, Friv='default', A_total_cm2=None):
    """
    Eq. S3 for V: b'_anoxic = b^M_anoxic × (F_in_V / Σ[A_x × b_x]).

    All burial rates in µg cm⁻² yr⁻¹; F_in_V in mol yr⁻¹.
    Unit conversion: divide µg total flux by (MM_V [g mol⁻¹] × 1e6 µg g⁻¹).

    A_total_cm2 : float, optional
        Total seafloor area [cm²]. Defaults to params.A_total_cm2 (modern).

    Returns
    -------
    b_prime : float or ndarray  [µg cm⁻² yr⁻¹]
    """
    A_oxic = compute_aoxic_V(A_anoxic_cm2, A_total_cm2)
    # Total sedimentary removal flux in µg yr⁻¹
    sum_Axbx_ug = (
        A_oxic                          * params.b_V_oxic
        + params.A_intermediate_V_cm2   * params.b_V_intermediate
        + A_anoxic_cm2                  * params.b_V_anoxic
    )
    # Convert to mol yr⁻¹: 1 g = 1e6 µg; MM_V in g mol⁻¹
    sum_Axbx_mol = sum_Axbx_ug / (params.MM_V * 1e6)

    if isinstance(Friv, str) and Friv == 'default':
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

    Calibrate on the MODERN (ETOPO) curve only. r_V is a modern-ocean scaling
    constant; recalibrating it on a paleo curve partly cancels the
    hypsometric signal you are trying to test.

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

def run_v_model(Z_m, area_cm2, Friv='default', A_total_cm2=None):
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
    Friv : 'default' or float
        Riverine input multiplier.
    A_total_cm2 : float, optional
        Total seafloor area [cm²]. None → params.A_total_cm2 (modern).
        For a paleo curve, pass area_cm2.max().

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
        'A_total_cm2'     : float    — total seafloor area used [cm²]
    """
    A_total = _resolve_A_total(A_total_cm2)
    A_anoxic = area_cm2

    # Rows where anoxic area exceeds the total give negative oxic area. The
    # modern ETOPO curve slightly overshoots params.A_total_cm2 at its deepest
    # rows (~100% anoxia)
    over = A_anoxic > A_total * 1.01
    if np.any(over):
        import warnings
        warnings.warn(
            f"{over.sum()} rows have area > A_total ({A_total:.3e} cm²; "
            f"curve max {A_anoxic.max():.3e}). Ignore those rows, or for a "
            "paleo curve pass A_total_cm2=area_cm2.max().",
            stacklevel=2,
        )

    aanoxic_frac = A_anoxic / A_total

    F_corg = cumulative_fcorg(Z_m, area_cm2)

    b_prime = compute_b_prime_anoxic_V(A_anoxic, Friv=Friv, A_total_cm2=A_total)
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
        'A_total_cm2':      A_total,
    }

# ---------------------------------------------------------------------------
# Mass-conservation check (V)
# ---------------------------------------------------------------------------

def check_mass_balance_V(A_anoxic_cm2, A_total_cm2=None):
    """
    Verify that V removal fluxes balance input flux at steady state.

    Returns concentration ratio [V]_t / [V]_M = b'_anoxic / b^M_anoxic.
    Must be > 0 everywhere; should equal ~1 at modern anoxic fraction (0.211%)
    when run with the modern A_total.
    """
    b_prime = compute_b_prime_anoxic_V(A_anoxic_cm2, A_total_cm2=A_total_cm2)
    conc_ratio = b_prime / params.b_V_anoxic
    ok = np.all(conc_ratio > 0)
    return ok, conc_ratio