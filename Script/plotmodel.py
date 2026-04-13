"""
plotmodel.py
"""

import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')  # non-interactive backend for script use
import matplotlib.pyplot as plt

import params
from model import load_hypsometric_data, run_v_model

def make_v_model_figure(output_dir='../Figure'):
    """
    Generate [V]_auth vs. anoxic seafloor fraction figure.

    No Kunert reference to compare against (V is novel); instead shows:
    - The BMAR uncertainty envelope (Gordondale member bounds)
    - A vertical line marking the modern anoxic seafloor fraction (0.211%)
    - Annotations for the modern [V]_auth at the central BMAR

    Reference: Nielsen (2020, Cambridge Elements, DOI:10.1017/9781108863438);
               Wu et al. (2019, GCA 244:403-415, DOI:10.1016/j.gca.2018.10.010)
    """
    os.makedirs(output_dir, exist_ok=True)
    cwd = Path(__file__).parent
    csv_path = os.path.join(cwd, 'hipsometric.csv')
    Z_m, area_cm2 = load_hypsometric_data(csv_path)
    res = run_v_model(Z_m, area_cm2)

    x_model = res['aanoxic_frac'] * 100  # %
    modern_frac_pct = params.A_anoxic_V_modern_cm2 / params.A_total_cm2 * 100

    # Interpolate modern [V]_auth at exactly the modern anoxic fraction
    v_modern_central = np.interp(modern_frac_pct, x_model, res['v_auth_central'])
    v_modern_max     = np.interp(modern_frac_pct, x_model, res['v_auth_bmar_min'])  # high enrichment
    v_modern_min_val = np.interp(modern_frac_pct, x_model, res['v_auth_bmar_max'])  # low enrichment

    print(f"V model at modern anoxic fraction ({modern_frac_pct:.3f}%):")
    print(f"  [V]_auth central BMAR : {v_modern_central:.1f} µg/g")
    print(f"  [V]_auth BMAR_min (high) : {v_modern_max:.1f} µg/g")
    print(f"  [V]_auth BMAR_max (low)  : {v_modern_min_val:.1f} µg/g")

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    fig.suptitle(
        'V Mass Balance Model — Predicted [V]$_{auth}$ vs. Anoxic Seafloor\n'
        '(Nielsen 2020; Wu et al. 2019)',
        fontsize=11, fontweight='bold')

    for ax, xlim, xscale, panel_label in zip(
            axes,
            [(0.0005, 100), (0, 10)],
            ['log', 'linear'],
            ['(a) log scale', '(b) linear scale (zoomed 0-10%)']):

        # BMAR uncertainty envelope
        ax.fill_between(x_model,
                        res['v_auth_bmar_max'],  # low enrichment
                        res['v_auth_bmar_min'],  # high enrichment
                        color='forestgreen', alpha=0.20, label='BMAR uncertainty band')
        ax.plot(x_model, res['v_auth_central'],
                color='forestgreen', linewidth=2.0, label='Model central (BMAR = 4.3e-3)')

        # Modern anoxic fraction marker
        ax.axvline(modern_frac_pct, color='dimgray', linewidth=1.2,
                   linestyle=':', label=f'Modern anoxic ({modern_frac_pct:.3f}%)')

        ax.set_xscale(xscale)
        ax.set_xlim(xlim)
        ax.set_ylim(0, None)
        ax.set_xlabel('Anoxic seafloor area (% of global)', fontsize=10)
        ax.set_ylabel('[V]$_{auth}$ (µg g$^{-1}$)', fontsize=10)
        ax.set_title(panel_label, fontsize=10)
        ax.legend(fontsize=8, loc='upper right')
        ax.grid(True, linestyle=':', alpha=0.5)

    # Annotate modern enrichment on linear panel
    axes[1].annotate(
        f'Modern: {v_modern_central:.0f} µg/g\n'
        f'(range {v_modern_min_val:.0f}–{v_modern_max:.0f} µg/g)',
        xy=(modern_frac_pct, v_modern_central),
        xytext=(modern_frac_pct + 0.3, v_modern_central * 0.85),
        fontsize=8, color='dimgray',
        arrowprops=dict(arrowstyle='->', color='dimgray', lw=0.8))

    fig.tight_layout()
    out_path = os.path.join(output_dir, 'v_model_output.png')
    fig.savefig(out_path, dpi=150, bbox_inches='tight')
    print(f"Figure saved to {out_path}")
    return res

if __name__ == '__main__':
    print("\n=== V Model ===")
    make_v_model_figure()