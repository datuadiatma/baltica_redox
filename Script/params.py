"""
params.py — All model parameters for V mass balance model.
"""

# ---------------------------------------------------------------------------
# Seafloor areas — total and fixed sink areas
# ---------------------------------------------------------------------------
# Total global seafloor area from ETOPO bathymetric data.
# Consistent with Menard & Smith (1966) value of 3.6 × 10⁸ km².
A_total_cm2 = 3.61663e18  # cm²

# ---------------------------------------------------------------------------
# BMAR — Bulk sediment Mass Accumulation Rate (site-specific, Gordondale Member)
# ---------------------------------------------------------------------------
# Derived from bulk density ρ_b = 2.7 g cm⁻³, sediment column thickness

# Kunert et al. (2023) Table 1 / SI.
# BMAR_central = 4.3e-3  # g cm⁻² yr⁻¹  (400 kyr median)
# BMAR_max = 5.7e-3      # g cm⁻² yr⁻¹  (300 kyr upper bound)
# BMAR_min = 3.4e-3      # g cm⁻² yr⁻¹  (500 kyr lower bound)

BMAR_central = 1.4e-3 # g cm⁻² yr⁻¹  
BMAR_max = 1.6e-3      # g cm⁻² yr⁻¹  
BMAR_min = 1.0e-3      # g cm⁻² yr⁻¹  

# ---------------------------------------------------------------------------
# Middelburg et al. (1997) organic-carbon flux parameterization — Eq. S4
# ---------------------------------------------------------------------------
# Benthic Corg flux as a function of water depth z (in metres).
#   b_Corg(z) = middelburg_A × exp(−middelburg_k × z)
middelburg_A = 0.5433   # prefactor [implicit units; see note below]
middelburg_k = 9.0e-4   # depth-decay constant [m⁻¹]

# ---------------------------------------------------------------------------
# Modern riverine flux multiplier
# ---------------------------------------------------------------------------
# Set to 1.0 for modern baseline; can be increased (e.g. 1–3×) to represent
# enhanced weathering scenarios as in Kunert et al. (2023) Os-isotope analysis.
riverine_multiplier = 1.0  # dimensionless

# ===========================================================================
# V — Vanadium parameters
# Sources: Nielsen (2020, Cambridge Elements, DOI:10.1017/9781108863438);
#          Wu et al. (2019, GCA 244:403–415, DOI:10.1016/j.gca.2018.10.010)
# ===========================================================================

# ---------------------------------------------------------------------------
# V — Modern seawater concentration
# ---------------------------------------------------------------------------
# GEOTRACES data; Ho et al. (2018), cited in Nielsen (2020, Fig. 1 caption).
V_modern_nM = 35.0  # nM  (nanomolar = nmol/kg)

# ---------------------------------------------------------------------------
# V — Riverine input flux (modern)
# ---------------------------------------------------------------------------
# Total global riverine V flux from Shiller & Mao (2000),
# cited in Nielsen (2020). Accounts for compositional variability,
# weathering styles, and estuarine effects.
F_in_V = 5.20e8  # mol yr⁻¹  (= F_in_V_rivers; Shiller & Mao 2000)

# ---------------------------------------------------------------------------
# V — Burial rates for each sink environment
# ---------------------------------------------------------------------------
# Value here is mass-balance-derived for modern steady-state closure:
#   b_V_oxic = (F_in_V − A_anoxic_modern × b_V_anoxic) / A_oxic_modern
#            = (2.649e16 − 7.319e15) / 3.609e18 = 5.312e-3 µg cm⁻² yr⁻¹
b_V_oxic = 5.312e-3  # µg cm⁻² yr⁻¹

# Intermediate (suboxic) sink: NEGLIGIBLE for V.
# Nielsen (2020, p. 7): "the net marine flux for sediments deposited under an
# oxygenated water column with <3 cm oxygen penetration is likely negligible.
b_V_intermediate = 0.0  # µg cm⁻² yr⁻¹  (negligible)

# Anoxic sink: vanadate reduced to vanadyl when BW O₂ < ~10 µM; incorporated
# into organic matter.  Does NOT require free H₂S — V drawdown observed in
# non-sulfidic anoxic waters (Shiller & Mao 1999; Owens et al. 2016; 
# Sahoo et al. 2016).
# Nielsen (2020) Table 1 average.
b_V_anoxic = 0.958  # µg cm⁻² yr⁻¹

# ---------------------------------------------------------------------------
# V — Fixed intermediate (suboxic) seafloor area
# ---------------------------------------------------------------------------
# Set to 0 — see b_V_intermediate note above.
A_intermediate_V_cm2 = 0.0  # cm²

# ---------------------------------------------------------------------------
# V — Modern anoxic seafloor area
# ---------------------------------------------------------------------------
# 764,000 km² with BW O₂ < 9 µM at the sediment–water interface.
# Helly & Levin (2004) global OMZ compilation, cited in Nielsen (2020, p. 8).
# 764,000 km² × 1e10 cm² km⁻² = 7.64e15 cm² = 0.211% of total seafloor.
A_anoxic_V_modern_cm2 = 7.64e15  # cm²  (= 0.211% of A_total_cm2)

# ---------------------------------------------------------------------------
# V — Tunable ratio r_V (calibration constant for offshore Corg scaling)
# ---------------------------------------------------------------------------
# Calibrated so that b^C_a = b^M_anoxic exactly at the modern V anoxic area
# (0.211% of total seafloor).  Derived numerically from Eq. S6:
#   r_V = b_V_anoxic × A_anoxic_V_modern / (F_corg_modern × MM_V)
# where F_corg_modern = cumulative Middelburg Corg flux at A = 7.64e15 cm².
# Value computed by calibrate_r_V() in model.py (see __main__ block).
r_V = 0.034646  # dimensionless calibration constant 


# ---------------------------------------------------------------------------
# Molar mass of V
# ---------------------------------------------------------------------------
# IUPAC 2021 standard atomic weight.
MM_V = 50.94  # g mol⁻¹

# ---------------------------------------------------------------------------
# Nonlinearity exponent (alpha) — V
# ---------------------------------------------------------------------------
# Same base case as Mo and Re: first-order linear scaling.
# Reinhard et al. (2013) base case; adopted here pending higher-order analysis.
alpha_V = 1.0  # dimensionless