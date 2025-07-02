import os
import sys
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import ipywidgets as widgets
from IPython.display import display, clear_output
import contextlib


# -- Suppress output (for Fortran/C print) --
@contextlib.contextmanager
def suppress_output():
    devnull = os.open(os.devnull, os.O_WRONLY)
    old_stdout_fd = os.dup(1)
    old_stderr_fd = os.dup(2)
    os.dup2(devnull, 1)
    os.dup2(devnull, 2)
    try:
        yield
    finally:
        os.dup2(old_stdout_fd, 1)
        os.dup2(old_stderr_fd, 2)
        os.close(devnull)


class CrocoVisualizer:
    def __init__(self, croco_grd_path):
        self.croco_grd = xr.open_dataset(croco_grd_path)
        self.h2d = self.croco_grd.hraw.values
        self.hraw2d = self.h2d.copy()
        self.hliss = self.croco_grd.h.values if "h" in self.croco_grd else None
        self.eta_rho, self.xi_rho = self.h2d.shape
        self.click_coords = (self.eta_rho // 2, self.xi_rho // 2)
        self.marker = None
        self.profile_line = None
        self.fig_h = None
        self.ax_h = None
        self.out = widgets.Output()

        self._init_widgets()
        self._register_callbacks()

    def _init_widgets(self):
        desc_style = {"description_width": "180px"}
        layout_small = widgets.Layout(width="300px")
        self.theta_s_slider = widgets.FloatSlider(
            value=5.0,
            min=0.0,
            max=10.0,
            step=0.1,
            description="theta_s (surface stretch)",
            style=desc_style,
            layout=layout_small,
        )
        self.theta_b_slider = widgets.FloatSlider(
            value=0.4,
            min=0.0,
            max=1.0,
            step=0.05,
            description="theta_b (bottom stretch)",
            style=desc_style,
            layout=layout_small,
        )
        self.hc_slider = widgets.FloatSlider(
            value=5.0,
            min=0.1,
            max=50.0,
            step=0.5,
            description="hc (critical depth)",
            style=desc_style,
            layout=layout_small,
        )
        self.rx0_slider = widgets.FloatSlider(
            value=0.1,
            min=0.01,
            max=0.2,
            step=0.005,
            description="Smoothing tol. (rx0)",
            style=desc_style,
            layout=layout_small,
        )
        self.N_slider = widgets.IntSlider(
            value=20,
            min=5,
            max=60,
            step=1,
            description="Vertical levels (N)",
            style=desc_style,
            layout=layout_small,
        )
        self.length_slider = widgets.IntSlider(
            value=20,
            min=2,
            max=100,
            step=2,
            description="Number of grid points",
            style=desc_style,
            layout=layout_small,
        )
        self.Vtransform_toggle = widgets.ToggleButtons(
            options=[1, 2],
            value=2,
            description="Vtransform",
            style=desc_style,
            layout=layout_small,
        )
        self.direction_toggle = widgets.ToggleButtons(
            options=["Row", "Column"],
            description="Orientation:",
            value="Row",
            style=desc_style,
            layout=layout_small,
        )
        self.show_croco_button = widgets.ToggleButton(
            value=False,
            description="Show CROCO Grid Profile",
            layout=widgets.Layout(width="220px"),
            style={"button_color": "#007acc", "font_weight": "bold"},
        )
        self.i_idx_input = widgets.BoundedIntText(
            value=self.click_coords[0],
            min=0,
            max=self.eta_rho - 1,
            step=1,
            description="Index i (ligne):",
            style=desc_style,
            layout=widgets.Layout(width="250px"),
        )
        self.j_idx_input = widgets.BoundedIntText(
            value=self.click_coords[1],
            min=0,
            max=self.xi_rho - 1,
            step=1,
            description="Index j (colonne):",
            style=desc_style,
            layout=widgets.Layout(width="250px"),
        )

    def _register_callbacks(self):
        for w in [
            self.theta_s_slider,
            self.theta_b_slider,
            self.hc_slider,
            self.rx0_slider,
            self.Vtransform_toggle,
            self.N_slider,
            self.length_slider,
            self.direction_toggle,
            self.show_croco_button,
        ]:
            w.observe(self._on_param_change, names="value")
        self.i_idx_input.observe(self._on_idx_change, names="value")
        self.j_idx_input.observe(self._on_idx_change, names="value")

    def _on_param_change(self, change):
        self._update_profile_line()
        self._update_profile_figure()

    def _on_idx_change(self, change):
        i = self.i_idx_input.value
        j = self.j_idx_input.value
        self.click_coords = (i, j)
        self._update_profile_figure()
        self._update_profile_line()
        if self.marker is not None:
            self.marker.remove()
        self.marker = self.ax_h.plot(j, i, "ro", markersize=8)[0]
        self.fig_h.canvas.draw_idle()

    def _sigma_to_z(self, sigma, h, theta_s, theta_b, hc, z_sfc=0, Vtransform=2):
        sigma = np.array(sigma)
        h = np.maximum(np.array(h), 0.1)
        Ns = len(sigma)
        sc = sigma
        Cs = (1 - theta_b) * np.sinh(theta_s * sc) / np.sinh(theta_s) + theta_b * (
            np.tanh(theta_s * (sc + 0.5)) - np.tanh(theta_s / 2)
        ) / (2 * np.tanh(theta_s / 2))
        h2d_ = np.tile(h, (Ns, 1))
        zeta = z_sfc * np.ones_like(h2d_)
        if Vtransform == 2:
            z0 = (hc * sc[:, None] + Cs[:, None] * h2d_) / (hc + h2d_)
            z = zeta + (zeta + h2d_) * z0
        else:
            z0 = sc[:, None] * hc + Cs[:, None] * (h2d_ - hc)
            z = z0 + zeta * (1 + z0 / np.maximum(h2d_, 1e-6))
        return z

    def _compute_rx0(self, h):
        return np.max(np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6))

    def _smooth_topo(self, h_profile):
        import toolsf

        rfact = self.rx0_slider.value
        topo = self.hraw2d.copy()
        i, j = self.click_coords
        half_len = self.length_slider.value // 2
        if self.direction_toggle.value == "Row":
            start = max(j - half_len, 0)
            end = min(j + half_len, self.xi_rho - 1)
            topo[i, start : end + 1] = h_profile
        else:
            start = max(i - half_len, 0)
            end = min(i + half_len, self.eta_rho - 1)
            topo[start : end + 1, j] = h_profile
        with suppress_output():
            topo_smoothed = toolsf.lsmooth(
                topo, self.h2d.min(), self.h2d.max(), rfact, self.croco_grd.mask_rho
            )
        if self.direction_toggle.value == "Row":
            return topo_smoothed[i, start : end + 1]
        else:
            return topo_smoothed[start : end + 1, j]

    def _plot_sigma(self, ax, z, h):
        for zi in z:
            ax.plot(np.arange(len(h)), zi, color="royalblue", linewidth=1)
        ax.plot(
            np.arange(len(h)),
            -h,
            color="black",
            linewidth=2,
            linestyle="--",
            label="Smoothed bottom",
        )

    def _update_profile_figure(self):
        i, j = self.click_coords
        direction = self.direction_toggle.value
        half_len = self.length_slider.value // 2
        if direction == "Row":
            start, end = max(j - half_len, 0), min(j + half_len, self.xi_rho - 1)
            indices = np.arange(start, end + 1)
            h_profile = self.h2d[i, start : end + 1]
            hraw_profile = self.hraw2d[i, start : end + 1]
            hliss_profile = (
                self.hliss[i, start : end + 1] if self.hliss is not None else None
            )
            idx_center = np.where(indices == j)[0][0]
        else:
            start, end = max(i - half_len, 0), min(i + half_len, self.eta_rho - 1)
            indices = np.arange(start, end + 1)
            h_profile = self.h2d[start : end + 1, j]
            hraw_profile = self.hraw2d[start : end + 1, j]
            hliss_profile = (
                self.hliss[start : end + 1, j] if self.hliss is not None else None
            )
            idx_center = np.where(indices == i)[0][0]

        if self.show_croco_button.value and self.hliss is not None:
            smoothed_h = hliss_profile
            title = f"CROCO Grid Profile | Indices {indices[0]}–{indices[-1]}"
        else:
            smoothed_h = self._smooth_topo(h_profile)
            actual_rx0 = self._compute_rx0(smoothed_h)
            title = f"{direction} {indices[0]}–{indices[-1]} | rx0 ≈ {actual_rx0:.3f}"

        sigma = np.linspace(-1, 0, self.N_slider.value)
        z_smooth = self._sigma_to_z(
            sigma,
            smoothed_h,
            self.theta_s_slider.value,
            self.theta_b_slider.value,
            self.hc_slider.value,
            z_sfc=0,
            Vtransform=self.Vtransform_toggle.value,
        )

        with self.out:
            clear_output(wait=True)
            fig, ax = plt.subplots(figsize=(14, 6))
            ax.plot(
                np.arange(len(hraw_profile)),
                -hraw_profile,
                color="gray",
                linestyle=":",
                linewidth=2,
                label="Raw bottom (hraw)",
            )
            self._plot_sigma(ax, z_smooth, smoothed_h)
            ax.axvline(
                idx_center,
                color="red",
                linestyle="--",
                linewidth=2,
                label="Selected Point",
            )
            ax.set_title(title)
            ax.set_ylabel("Depth (m)")
            ax.set_xlabel("Horizontal Index")
            ax.grid(True)
            ax.legend()
            plt.show()

    def _update_profile_line(self):
        if self.ax_h is None or self.click_coords is None:
            return
        i, j = self.click_coords
        half_len = self.length_slider.value // 2
        if self.profile_line is not None:
            self.profile_line.remove()
        if self.direction_toggle.value == "Row":
            start, end = max(j - half_len, 0), min(j + half_len, self.xi_rho - 1)
            self.profile_line = self.ax_h.plot(
                np.arange(start, end + 1), [i] * (end - start + 1), "r-", linewidth=3
            )[0]
        else:
            start, end = max(i - half_len, 0), min(i + half_len, self.eta_rho - 1)
            self.profile_line = self.ax_h.plot(
                [j] * (end - start + 1), np.arange(start, end + 1), "r-", linewidth=3
            )[0]
        self.fig_h.canvas.draw_idle()

    def _on_click(self, event):
        if event.inaxes is None or event.xdata is None or event.ydata is None:
            return
        i = int(round(event.ydata))
        j = int(round(event.xdata))
        if not (0 <= i < self.eta_rho and 0 <= j < self.xi_rho):
            return
        self.click_coords = (i, j)
        self.i_idx_input.value = i
        self.j_idx_input.value = j
        self._update_profile_figure()
        self._update_profile_line()
        if self.marker is not None:
            self.marker.remove()
        self.marker = self.ax_h.plot(j, i, "ro", markersize=8)[0]
        self.fig_h.canvas.draw_idle()

    def show_map(self):
        self.fig_h, self.ax_h = plt.subplots(figsize=(10, 10))
        im = self.ax_h.imshow(self.h2d, cmap="viridis")
        plt.colorbar(im, ax=self.ax_h, label="Depth (m)")
        self.ax_h.set_title("Croco hraw Depth Map\n(Click to select point)")
        self.marker = self.ax_h.plot(
            self.click_coords[1], self.click_coords[0], "ro", markersize=8
        )[0]
        self.fig_h.canvas.mpl_connect("button_press_event", self._on_click)
        plt.show()

    def show_widgets(self):
        display(
            widgets.VBox(
                [
                    widgets.HBox(
                        [self.theta_s_slider, self.theta_b_slider, self.hc_slider]
                    ),
                    widgets.HBox(
                        [self.Vtransform_toggle, self.rx0_slider, self.N_slider]
                    ),
                    widgets.HBox([self.direction_toggle, self.length_slider]),
                    widgets.HBox([self.i_idx_input, self.j_idx_input]),
                    widgets.HBox([self.show_croco_button]),
                    self.out,
                ]
            )
        )
        self._update_profile_figure()
