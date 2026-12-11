import matplotlib.pyplot as plt
import scipy.io as sio
from fooof import FOOOF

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