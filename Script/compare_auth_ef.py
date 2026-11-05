from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

# data dir
data_dir = Path(__file__).resolve().parents[1] / "Data"
fig_dir = Path(__file__).resolve().parents[1] / "Figure"
krap = data_dir / "krapperup.csv"
lerh = data_dir / "lerhamn.csv"

# Load data
k_df = pd.read_csv(krap)
lr_df = pd.read_csv(lerh)

# PAAS Concentration in ppm
V_PAAS = 140
Mo_PAAS = 1
Mn_PAAS = 851.9
Al_PAAS = 100024

for df in [k_df, lr_df]:
    df['Mn_EF'] = (df['Mn']/df['Al']) / (Mn_PAAS/Al_PAAS)
    df['Mo_EF'] = (df['Mo']/df['Al']) / (Mo_PAAS/Al_PAAS)
    df['V_EF'] = (df['V']/df['Al']) / (V_PAAS/Al_PAAS)
    df['Mn_auth'] = df['Mn'] - (Mn_PAAS/Al_PAAS * df['Al'])
    df['Mo_auth'] = df['Mo'] - (Mo_PAAS/Al_PAAS * df['Al'])
    df['V_auth'] = df['V'] - (V_PAAS/Al_PAAS * df['Al'])

# Plot
fig, ax = plt.subplots(1, 3, figsize=(10, 3))
metal = ['Mn', 'V', 'Mo']
df = [k_df, lr_df]

for df, lab in zip(df, ['Krapperup', 'Lerhamn']):
    for i , me in enumerate(metal):
        ef = f"{me}_EF"
        au = f"{me}_auth"
        ax[i].scatter(df[ef], df[au], label=lab)
        ax[i].set_xlabel(f"{me}"r"$_{EF}$", fontsize=12)
        ax[i].set_ylabel(f"{me}"r"$_{auth}$", fontsize=12)
ax[0].legend()
fig.tight_layout()
plt.savefig(fig_dir / "compare_auth_ef.png", dpi=300)
plt.show()