import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
import scipy.io as sio
from fooof import FOOOF

# Load PSDs and frequency vector saved from MATLAB
data = sio.loadmat("psd_ec_eo.mat")
f = data["f"].squeeze()

channels = ["TP7", "TP8", "Oz", "Fz"]

psds_ec = [
    data["pxx_ec_tp7"].squeeze(),
    data["pxx_ec_tp8"].squeeze(),
    data["pxx_ec_oz"].squeeze(),
    data["pxx_ec_fz"].squeeze(),
]

psds_eo = [
    data["pxx_eo_tp7"].squeeze(),
    data["pxx_eo_tp8"].squeeze(),
    data["pxx_eo_oz"].squeeze(),
    data["pxx_eo_fz"].squeeze(),
]

# Create figure for full-model residuals
fig, axes = plt.subplots(
    2, 2, figsize=(11, 7), sharex=True, sharey=True
)

for ax, ch, p_ec, p_eo in zip(
    axes.flat, channels, psds_ec, psds_eo
):

    # Initialize FOOOF models
    fm_ec = FOOOF(aperiodic_mode="fixed", verbose=False)
    fm_eo = FOOOF(aperiodic_mode="fixed", verbose=False)

    # Fit over 2-40 Hz, including alpha band
    fm_ec.fit(f, p_ec, [2, 40])
    fm_eo.fit(f, p_eo, [2, 40])

    # Extract offset and aperiodic exponent
    b_ec, chi_ec = fm_ec.aperiodic_params_
    b_eo, chi_eo = fm_eo.aperiodic_params_

    # Observed log10 PSD
    y_ec = fm_ec.power_spectrum
    y_eo = fm_eo.power_spectrum

    # Full FOOOF model residuals
    # Includes periodic and aperiodic components
    res_full_ec = y_ec - fm_ec.fooofed_spectrum_
    res_full_eo = y_eo - fm_eo.fooofed_spectrum_

    # Full-model R²
    r2_full_ec = 1 - np.sum(res_full_ec**2) / np.sum(
        (y_ec - np.mean(y_ec))**2
    )

    r2_full_eo = 1 - np.sum(res_full_eo**2) / np.sum(
        (y_eo - np.mean(y_eo))**2
    )

    # Display fitting parameters and R² values
    print(f"\n--- {ch} ---")

    print(
        f"EC: b={b_ec:.4f}, chi={chi_ec:.4f}, "
        f"R2={r2_full_ec:.4f}"
    )

    print(
        f"EO: b={b_eo:.4f}, chi={chi_eo:.4f},R2={r2_full_eo:.4f}"
    )

    # Plot full-model residuals
    ax.plot(fm_ec.freqs, res_full_ec, label="EC")
    ax.plot(fm_eo.freqs, res_full_eo, label="EO")

    # Zero residual reference line
    ax.axhline(0, linestyle="--", color="k", linewidth=1)

    # Display only full-model R² on graphs
    ax.set_title(
        f"{ch} (EC $R^2$={r2_full_ec:.2f}, "
        f"EO $R^2$={r2_full_eo:.2f})"
    )

    # Axis formatting
    ax.set_xlim(2, 40)
    ax.set_xscale("log")
    ax.set_xticks([2, 5, 10, 20, 40])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())

    ax.legend()
    ax.grid(alpha=0.3)

# Axis labels
for ax in axes[1, :]:
    ax.set_xlabel("Frequency (Hz, log scale)")

for ax in axes[:, 0]:
    ax.set_ylabel("Log$_{10}$ PSD Residual")

# Figure title
fig.suptitle(
    "FOOOF Full-Model Residuals (2–40 Hz)",
    fontsize=13
)

fig.tight_layout()
plt.show()