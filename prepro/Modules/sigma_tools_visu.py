# sigma_tool.py

import numpy as np
import matplotlib.pyplot as plt
import ipywidgets as widgets


# ----- main functions -----


def sigma_to_z(sigma, h, theta_s, theta_b, hc, z_sfc=0, Vtransform=2):
    sigma = np.array(sigma)
    h = np.array(h)
    Ns = len(sigma)

    sc = sigma
    Cs = (1 - theta_b) * np.sinh(theta_s * sc) / np.sinh(theta_s) + theta_b * (
        np.tanh(theta_s * (sc + 0.5)) - np.tanh(theta_s / 2)
    ) / (2 * np.tanh(theta_s / 2))

    h2d = np.tile(h, (Ns, 1))
    zeta = z_sfc * np.ones_like(h2d)

    if Vtransform == 2:
        z0 = (hc * sc[:, None] + Cs[:, None] * h2d) / (hc + h2d)
        z = zeta + (zeta + h2d) * z0
    else:
        z0 = sc[:, None] * hc + Cs[:, None] * (h2d - hc)
        z = z0 + zeta * (1 + z0 / np.maximum(h2d, 1e-6))

    return z


def compute_rx0(h):
    return np.max(np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6))


def smooth_topo(h, rx0_max, max_iter=500):
    h = h.copy()
    for _ in range(max_iter):
        rx0 = np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6)
        if np.max(rx0) <= rx0_max:
            break
        for i in range(1, len(h) - 1):
            delta = h[i + 1] - h[i]
            denom = h[i + 1] + h[i]
            if denom == 0:
                continue
            rx = np.abs(delta) / denom
            if rx > rx0_max:
                h[i] = 0.5 * (h[i] + h[i + 1])
    return h


def realistic_topo():
    h = np.zeros(1000)
    h[:100] = np.linspace(0, 5, 100)  # plage
    h[100:300] = 20  # lagon
    h[300:320] = np.linspace(20, 1, 20)  # barrière
    h[320:520] = np.linspace(1, 4000, 200)  # tombant
    h[520:920] = 4000  # fond
    h[920:970] = np.linspace(4000, 60, 50)  # mont sous-marin
    h[970:] = np.linspace(60, 4000, 30)  # retour à l’abyssal
    return h


def plot_sigma(ax, z, h, title, zoom=False):
    for zi in z:
        ax.plot(np.arange(len(h)), zi, color="royalblue", linewidth=1)
    ax.plot(
        np.arange(len(h)),
        -h,
        color="black",
        linewidth=2,
        linestyle="--",
        label="Bottom",
    )
    ax.set_title(title)
    ax.set_ylabel("Depth (m)")
    ax.set_xlabel("Horizontal Index")
    ax.grid(True)
    if zoom:
        ax.set_xlim(0, 350)
        ax.set_ylim(-30, 5)
    else:
        ax.set_ylim(np.min(z) * 1.1, 5)


# Widgets
theta_s_slider = widgets.FloatSlider(
    value=5.0, min=0.0, max=10.0, step=0.1, description="theta_s"
)
theta_b_slider = widgets.FloatSlider(
    value=0.4, min=0.0, max=1.0, step=0.05, description="theta_b"
)
hc_slider = widgets.FloatSlider(
    value=5.0, min=0.1, max=50.0, step=0.5, description="hc"
)
Vtransform_toggle = widgets.ToggleButtons(
    options=[1, 2], description="Vtransform", value=2
)
rx0_slider = widgets.FloatSlider(
    value=0.1,
    min=0.01,
    max=0.2,
    step=0.005,
    description="Slope parameter (rx0_max)",
    readout_format=".3f",
)
N_slider = widgets.IntSlider(
    value=20, min=5, max=60, step=1, description="Nb sigma (N)"
)


# Callback
def update_plot(theta_s, theta_b, hc, Vtransform, rx0_max, N):
    sigma = np.linspace(-1, 0, N)
    raw_h = realistic_topo()
    smoothed_h = smooth_topo(raw_h, rx0_max)
    actual_rx0 = compute_rx0(smoothed_h)

    z = sigma_to_z(
        sigma, smoothed_h, theta_s, theta_b, hc, z_sfc=0, Vtransform=Vtransform
    )

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10), sharex=False)
    plot_sigma(
        ax1, z, smoothed_h, title=f"Full profile | rx0 ≈ {actual_rx0:.3f}", zoom=False
    )
    plot_sigma(ax2, z, smoothed_h, title="Zoom on lagoon/barrier", zoom=True)
    plt.tight_layout()
    plt.show()


# Interface
ui = widgets.VBox(
    [theta_s_slider, theta_b_slider, hc_slider, Vtransform_toggle, rx0_slider, N_slider]
)

out = widgets.interactive_output(
    update_plot,
    {
        "theta_s": theta_s_slider,
        "theta_b": theta_b_slider,
        "hc": hc_slider,
        "Vtransform": Vtransform_toggle,
        "rx0_max": rx0_slider,
        "N": N_slider,
    },
)

# display(ui, out)
