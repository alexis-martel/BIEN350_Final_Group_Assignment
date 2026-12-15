import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
import scipy.io as sio
from fooof import FOOOF
'''
# Load linear-spaced PSDs and frequency vector saved from MATLAB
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

# Create one 2x2 figure window for all 4 channels
fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey=True)

for ax, ch, p_ec, p_eo in zip(axes.flat, channels, psds_ec, psds_eo):
    fm_ec = FOOOF(aperiodic_mode="fixed", verbose=False)
    fm_eo = FOOOF(aperiodic_mode="fixed", verbose=False)

    fm_ec.fit(f, p_ec, [2, 40])
    fm_eo.fit(f, p_eo, [2, 40])

    # Fixed mode returns [offset (b), exponent (chi)]
    b_ec, chi_ec = fm_ec.aperiodic_params_
    b_eo, chi_eo = fm_eo.aperiodic_params_

    r2_ec = fm_ec.r_squared_
    r2_eo = fm_eo.r_squared_

    print(
        f"{ch:3s} | EC: b={b_ec:.3f}, chi={chi_ec:.3f}, R2={r2_ec:.3f} | "
        f"EO: b={b_eo:.3f}, chi={chi_eo:.3f}, R2={r2_eo:.3f}"
    )

    res_ec = fm_ec.power_spectrum - fm_ec.fooofed_spectrum_
    res_eo = fm_eo.power_spectrum - fm_eo.fooofed_spectrum_

    ax.plot(fm_ec.freqs, res_ec, label="EC")
    ax.plot(fm_eo.freqs, res_eo, label="EO")
    ax.axhline(0, linestyle="--", color="k", linewidth=1)
    ax.set_title(f"{ch} (EC R2={r2_ec:.2f}, EO R2={r2_eo:.2f})")
    ax.legend()

# Add shared axis labels on the outer edges
for ax in axes[1, :]:
    ax.set_xlabel("Frequency (Hz)")
for ax in axes[:, 0]:
    ax.set_ylabel("Residual (log10 PSD)")

fig.suptitle("FOOOF Residuals Across Channels (2-40 Hz)", fontsize=13)
plt.tight_layout()
plt.show()
'''
import numpy as np
import matplotlib.pyplot as plt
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

# Create figure for aperiodic residuals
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

    # Extract intercept (b) and aperiodic exponent (chi)
    b_ec, chi_ec = fm_ec.aperiodic_params_
    b_eo, chi_eo = fm_eo.aperiodic_params_

    # Aperiodic relation: log10(P) = b - chi*log10(f)
    ap_ec = b_ec - chi_ec * np.log10(fm_ec.freqs)
    ap_eo = b_eo - chi_eo * np.log10(fm_eo.freqs)

    # Observed log10 PSD
    y_ec = fm_ec.power_spectrum
    y_eo = fm_eo.power_spectrum

    # Residuals of the aperiodic relation only
    res_ec = y_ec - ap_ec
    res_eo = y_eo - ap_eo

    # Exclude alpha band when evaluating goodness of fit
    # Use the same frequency bins as MATLAB linear regression
    idx_ec = (fm_ec.freqs < 8) | (fm_ec.freqs > 13)
    idx_eo = (fm_eo.freqs < 8) | (fm_eo.freqs > 13)

    # Goodness of fit: R² = 1 - SSres/SStot
    r2_ec = 1 - np.sum(res_ec[idx_ec]**2) / np.sum(
        (y_ec[idx_ec] - np.mean(y_ec[idx_ec]))**2
    )

    r2_eo = 1 - np.sum(res_eo[idx_eo]**2) / np.sum(
        (y_eo[idx_eo] - np.mean(y_eo[idx_eo]))**2
    )

    # Display aperiodic fitting parameters
    print(
        f"{ch:3s} | "
        f"EC: b={b_ec:.4f}, chi={chi_ec:.4f}, R2={r2_ec:.4f} | "
        f"EO: b={b_eo:.4f}, chi={chi_eo:.4f}, R2={r2_eo:.4f}"
    )

    # Plot aperiodic residuals across the entire fitting range
    ax.plot(fm_ec.freqs, res_ec, label="EC")
    ax.plot(fm_eo.freqs, res_eo, label="EO")

    ax.axhline(0, linestyle="--", color="k", linewidth=1)

    # Highlight alpha band excluded from R² calculation
    ax.axvspan(8, 13, color="gray", alpha=0.15)

    ax.set_title(
        f"{ch} (EC $R^2$={r2_ec:.2f}, EO $R^2$={r2_eo:.2f})"
    )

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

fig.suptitle(
    "FOOOF Aperiodic Fit Residuals (2–40 Hz)",
    fontsize=13
)

fig.tight_layout()
plt.show()
