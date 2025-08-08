# DEPENDENCIES
# -------------------------------------------------------------------------------
import os
import sys
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import ipywidgets as widgets
from IPython.display import display, clear_output
from Modules.sigmagrid_tools import scoord2z
from Modules.utils import compute_rx0, smooth_profile_line, realistic_topo_NC
from Modules.plot_tools import plot_sigma
from Modules.widget import sigma_editor_widgets
import cartopy.crs as ccrs
from Modules.plot_tools import plot_grid


# -------------------------------------------------------------------------------


class SigmaVisualizer:
    def __init__(self, croco_grd_path=None):
        if croco_grd_path is not None:
            # Mode CROCO
            self.croco_grd = xr.open_dataset(croco_grd_path)
            self.h2d = self.croco_grd.hraw.values
            self.hraw2d = self.h2d.copy()
            self.hliss = self.croco_grd.h.values if "h" in self.croco_grd else None
            self.mask_rho = self.croco_grd.mask_rho
            self.is_croco = True
            self.eta_rho, self.xi_rho = self.h2d.shape
            self.click_coords = (self.eta_rho // 2, self.xi_rho // 2)
        else:
            # Mode bathy synthétique
            self.is_croco = False
            self.h1d = realistic_topo_NC()  # 1D array
            self.hraw1d = self.h1d.copy()
            self.h2d = None
            self.hraw2d = None
            self.hliss = None

        self.marker = None
        self.profile_line = None
        self.fig_h = None
        self.ax_h = None
        self.out = widgets.Output()

        self._init_widgets()
        self._register_callbacks()

    def _init_widgets(self):

        editor_box, sigma_widgets = sigma_editor_widgets(
            croco_mode=self.is_croco,
            grid_shape=(self.eta_rho, self.xi_rho) if self.is_croco else None,
        )

        self.sigma_widgets = sigma_widgets
        self.editor_box = editor_box  # Will be used in `show_widgets`

        # Assign individual widgets for internal use
        self.theta_s_slider = sigma_widgets["theta_s"]
        self.theta_b_slider = sigma_widgets["theta_b"]
        self.hc_slider = sigma_widgets["hc"]
        self.rx0_slider = sigma_widgets["rx0"]
        self.N_slider = sigma_widgets["N"]
        self.length_slider = sigma_widgets["length"]
        self.Vtransform_toggle = sigma_widgets["Vtransform"]

        # Only if CROCO
        if "direction" in sigma_widgets:
            self.direction_toggle = sigma_widgets["direction"]
            self.show_croco_button = sigma_widgets["show_croco"]
            self.i_idx_input = sigma_widgets["i_idx"]
            self.j_idx_input = sigma_widgets["j_idx"]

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
        # self.marker = self.ax_h.plot(j, i, "ro", markersize=8)[0]
        # i_img = self.h2d.shape[0] - 1 - i
        # self.marker = self.ax_h.plot(j, i_img, "ro", markersize=8)[0]
        xi = self.click_coords[1]
        eta = self.click_coords[0]

        lon_marker = self.croco_grd.lon_rho.values[eta, xi]
        lat_marker = self.croco_grd.lat_rho.values[eta, xi]

        self.marker = self.ax_h.plot(
            lon_marker, lat_marker, "ro", markersize=8, transform=ccrs.PlateCarree()
        )[0]
        # self.marker = self.ax_h.plot(j, i, "ro", markersize=8)[0]
        self.fig_h.canvas.draw_idle()

    def _update_profile_figure(self):
        if self.is_croco == False:

            smoothed_h = smooth_profile_line(
                hraw2d=None,
                rfact=self.rx0_slider.value,
                hraw1d=self.hraw1d,  # ici on donne directement le profil
                mask_rho=np.zeros_like(self.hraw1d),
            )
            # smoothed_h = smooth_topo(raw_h, rx0_max)
            actual_rx0 = compute_rx0(smoothed_h)

            z_smooth, _ = scoord2z(
                point_type="r",
                zeta=0.0,  # np.zeros_like(smoothed_h),
                topo=smoothed_h,
                theta_s=self.theta_s_slider.value,
                theta_b=self.theta_b_slider.value,
                N=self.N_slider.value,
                hc=self.hc_slider.value,
                scoord="new2008" if self.Vtransform_toggle.value == 2 else "old1994",
            )

            fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10), sharex=False)
            plot_sigma(
                ax1,
                z_smooth,
                smoothed_h,
                title=f"Full profile | rx0 ≈ {actual_rx0:.3f}",
                zoom=False,
                rx0_threshold=self.rx0_slider.value,
                actual_rx0=actual_rx0,
            )
            plot_sigma(
                ax2, z_smooth, smoothed_h, title="Zoom on lagoon/barrier", zoom=True
            )
            plt.tight_layout()
            plt.show()

        else:
            i, j = self.click_coords
            direction = self.direction_toggle.value
            half_len = self.length_slider.value // 2
            if direction == "Row":
                start, end = max(j - half_len, 0), min(j + half_len, self.xi_rho - 1)
                indices = np.arange(start, end + 1)
                # h_profile = self.h2d[i, start : end + 1]
                hraw_profile = self.hraw2d[i, start : end + 1]
                hliss_profile = (
                    self.hliss[i, start : end + 1] if self.hliss is not None else None
                )
                idx_center = np.where(indices == j)[0][0]
                # indices_img = indices  # no vertical flip needed for row profile
                # Pour la ligne verticale dans le plot, i est à corriger pour l'affichage
                # i_img = self.h2d.shape[0] - 1 - i

            else:
                # Correction i pour imshow vertical flip
                # i_img = self.h2d.shape[0] - 1 - i
                # start, end = max(i_img - half_len, 0), min(
                #     i_img + half_len, self.eta_rho - 1
                # )
                # indices = np.arange(start, end + 1)
                # hraw_profile = self.hraw2d[start : end + 1, j]
                # hliss_profile = (
                #     self.hliss[start : end + 1, j] if self.hliss is not None else None
                # )
                # idx_center = np.where(indices == i_img)[0][0]

                start, end = max(i - half_len, 0), min(i + half_len, self.eta_rho - 1)
                indices = np.arange(start, end + 1)
                hraw_profile = self.hraw2d[start : end + 1, j]
                hliss_profile = (
                    self.hliss[start : end + 1, j] if self.hliss is not None else None
                )
                idx_center = np.where(indices == i)[0][0]
                # indices_img = np.flip(
                #    (self.h2d.shape[0] - 1) - indices
                # )  # self.h2d.shape[0] - 1 - indices

                # start, end = max(i - half_len, 0), min(i + half_len, self.eta_rho - 1)
                # indices = np.arange(start, end + 1)
                # # h_profile = self.h2d[start : end + 1, j]
                # hraw_profile = self.hraw2d[start : end + 1, j]
                # hliss_profile = (
                #     self.hliss[start : end + 1, j] if self.hliss is not None else None
                # )
                # idx_center = np.where(indices == i)[0][0]

            if self.show_croco_button.value and self.hliss is not None:
                smoothed_h = hliss_profile
                title = f"CROCO Grid Profile | Indices {indices[0]}–{indices[-1]}"
                actual_rx0 = 0.2  # ARECUP DANS ATTRIBUT??
            else:
                smoothed_h = smooth_profile_line(
                    hraw2d=self.hraw2d,
                    xi_rho=self.xi_rho,
                    eta_rho=self.eta_rho,
                    mask_rho=self.croco_grd.mask_rho,
                    i=self.click_coords[0],
                    j=self.click_coords[1],
                    direction=self.direction_toggle.value,
                    half_len=self.length_slider.value // 2,
                    rfact=self.rx0_slider.value,
                )
                actual_rx0 = compute_rx0(smoothed_h)
                title = (
                    f"{direction} {indices[0]}–{indices[-1]} | rx0 ≈ {actual_rx0:.3f}"
                )

            z_smooth, Cs = scoord2z(
                point_type="r",
                zeta=0.0,  # np.zeros_like(smoothed_h),
                topo=smoothed_h,
                theta_s=self.theta_s_slider.value,
                theta_b=self.theta_b_slider.value,
                N=self.N_slider.value,
                hc=self.hc_slider.value,
                scoord="new2008" if self.Vtransform_toggle.value == 2 else "old1994",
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
                plot_sigma(
                    ax,
                    z_smooth,
                    smoothed_h,
                    title=title,
                    rx0_threshold=self.rx0_slider.value,
                    actual_rx0=actual_rx0,
                )

                ax.axvline(
                    idx_center,
                    color="red",
                    linestyle="--",
                    linewidth=2,
                    label="Selected Point",
                )
                # ax.set_title(title)
                ax.set_ylabel("Depth (m)")
                ax.set_xlabel("Horizontal Index")
                ax.grid(True)
                ax.legend()
                # ax.invert_yaxis()  # pour que la surface soit en haut
                plt.show()

    def _update_profile_line(self):
        if self.ax_h is None or self.click_coords is None:
            return
        # i, j = self.click_coords
        eta, xi = self.click_coords
        # i_img = self.h2d.shape[0] - 1 - i
        half_len = self.length_slider.value // 2
        if self.profile_line is not None:
            self.profile_line.remove()
        if self.direction_toggle.value == "Row":
            start, end = max(xi - half_len, 0), min(xi + half_len, self.xi_rho - 1)
            x = np.arange(start, end + 1)
            y = np.full_like(x, eta)
        else:  # Colonne
            start, end = max(eta - half_len, 0), min(eta + half_len, self.eta_rho - 1)
            x = np.full(end - start + 1, xi)
            y = np.arange(start, end + 1)
        # if self.direction_toggle.value == "Row":
        #     start, end = max(j - half_len, 0), min(j + half_len, self.xi_rho - 1)
        #     # self.profile_line = self.ax_h.plot( #activé avant
        #     #     np.arange(start, end + 1),
        #     #     [i_img] * (end - start + 1),
        #     #     "r-",
        #     #     linewidth=3,
        #     # )[0]
        #     x = np.arange(start, end + 1)
        #     # y = np.full_like(x, i_img)
        #     y = np.full_like(x, i)
        # else:
        #     # self.profile_line = self.ax_h.plot(
        #     #     [j] * (end - start + 1), np.arange(start, end + 1), "r-", linewidth=3
        #     # )[0]
        #     # start, end = max(i_img - half_len, 0), min(
        #     #     i_img + half_len, self.eta_rho - 1
        #     # )
        #     # self.profile_line = self.ax_h.plot( #activé avant
        #     #     [j] * (end - start + 1),
        #     #     np.arange(start, end + 1),
        #     #     "r-",
        #     #     linewidth=3,
        #     # )[0]
        #     # self.profile_line = self.ax_h.plot( #activé avant
        #     #     [j] * (abs(i_img_start - i_img_end) + 1),
        #     #     np.linspace(i_img_start, i_img_end, abs(i_img_start - i_img_end) + 1),
        #     #     "r-",
        #     #     linewidth=3,
        #     # )[0]
        #     start, end = max(i - half_len, 0), min(i + half_len, self.eta_rho - 1)
        #     x = np.full(end - start + 1, j)
        #     y = np.arange(start, end + 1)
        #     # Convert y to image coordinates (because imshow flips vertically)
        #     # y = self.h2d.shape[0] - 1 - y

        lon_profile_line = self.croco_grd.lon_rho.values[y, x]
        lat_profile_line = self.croco_grd.lat_rho.values[y, x]

        print("Lon line:", lon_profile_line.min(), lon_profile_line.max())
        print("Lat line:", lat_profile_line.min(), lat_profile_line.max())
        print("Axes limits:", self.ax_h.get_xlim(), self.ax_h.get_ylim())

        self.profile_line = self.ax_h.plot(
            lon_profile_line,
            lat_profile_line,
            "r-",
            linewidth=3,
            transform=ccrs.PlateCarree(),
        )[0]
        self.fig_h.canvas.draw_idle()

    def _on_click(self, event):
        if event.inaxes is None or event.xdata is None or event.ydata is None:
            return
        # i_img = int(round(event.ydata))
        # i = int(round(event.ydata))
        # j = int(round(event.xdata))
        lon_click = event.xdata
        lat_click = event.ydata
        # Synchronisation verticale (car imshow inverse)
        # i = self.h2d.shape[0] - 1 - i_img  # i est l'indice réel dans h2d

        # Trouver l'indice (eta, xi) le plus proche
        lon_rho = self.croco_grd.lon_rho.values
        lat_rho = self.croco_grd.lat_rho.values
        dist2 = (lon_rho - lon_click) ** 2 + (lat_rho - lat_click) ** 2
        eta, xi = np.unravel_index(np.argmin(dist2), dist2.shape)

        # if not (0 <= i < self.eta_rho and 0 <= j < self.xi_rho):
        #     return
        # self.click_coords = (i, j)
        # self.i_idx_input.value = i
        # self.j_idx_input.value = j
        # Stocker comme indices
        self.click_coords = (eta, xi)
        self.i_idx_input.value = eta
        self.j_idx_input.value = xi

        self._update_profile_figure()
        self._update_profile_line()
        if self.marker is not None:
            self.marker.remove()
        # self.marker = self.ax_h.plot(j, i_img, "ro", markersize=8)[0]
        # xi = self.click_coords[1]
        # eta = self.click_coords[0]

        # lon_marker = self.croco_grd.lon_rho.values[eta, xi]
        # lat_marker = self.croco_grd.lat_rho.values[eta, xi]

        # self.marker = self.ax_h.plot(
        #     lon_marker, lat_marker, "ro", markersize=8, transform=ccrs.PlateCarree()
        # )[0]
        self.marker = self.ax_h.plot(
            lon_rho[eta, xi],
            lat_rho[eta, xi],
            "ro",
            markersize=8,
            transform=ccrs.PlateCarree(),
        )[0]
        # self.marker = self.ax_h.plot(j, i, "ro", markersize=8)[0]
        self.fig_h.canvas.draw_idle()

    def show_map(self):
        # self.fig_h, self.ax_h = plt.subplots(figsize=(10, 10))
        self.fig_h, self.ax_h = plt.subplots(
            subplot_kw={"projection": ccrs.PlateCarree()}, figsize=(12, 6)
        )

        class CrocoLike:
            pass

        croco_like = CrocoLike()
        croco_like.lon = self.croco_grd.lon_rho.values
        croco_like.lat = self.croco_grd.lat_rho.values
        croco_like.lonp = self.croco_grd.lon_psi.values
        croco_like.latp = self.croco_grd.lat_psi.values
        croco_like.maskr = self.croco_grd.mask_rho.values

        croco_like.pm = self.croco_grd.pm.values
        croco_like.pn = self.croco_grd.pn.values
        croco_like.angle = self.croco_grd.angle.values
        croco_like.hraw = self.croco_grd.hraw.values
        croco_like.h = self.croco_grd.h.values

        self.ax_h, _, colorbar = plot_grid(
            outputs=croco_like,  # self.croco_grd,  # ou ton objet contenant lon, lat, hraw, etc.
            figure=self.fig_h,
            ax=self.ax_h,
            zview="hraw",  # ou "h", "maskr", etc.
            cmap="viridis_r",
            plot_shape=True,
            plot_mask=True,
        )
        # im = self.ax_h.imshow(self.h2d, cmap="viridis")
        # self.ax_h.invert_yaxis()  # ← corrige l’inversion verticale
        # plt.colorbar(im, ax=self.ax_h, label="Depth (m)", shrink=0.6)
        colorbar.set_label("Depth (m)")
        self.fig_h.subplots_adjust(bottom=0.3)
        # colorbar.ax.tick_params(labelsize=10)
        # colorbar.ax.set_aspect(0.6)

        self.ax_h.set_title("Croco hraw Depth Map\n(Click to select point)")
        # self.ax_h.set_xlabel("xi_rho")
        # self.ax_h.set_ylabel("eta_rho")
        self.ax_h.set_xlabel("Longitude")
        self.ax_h.set_ylabel("Latitude")

        # Plot of marker
        xi = self.click_coords[1]
        eta = self.click_coords[0]

        lon_marker = croco_like.lon[eta, xi]
        lat_marker = croco_like.lat[eta, xi]

        self.marker = self.ax_h.plot(
            lon_marker, lat_marker, "ro", markersize=8, transform=ccrs.PlateCarree()
        )[0]
        # self.marker = self.ax_h.plot(
        #     self.click_coords[1], self.click_coords[0], "ro", markersize=8
        # )[0]
        self.fig_h.canvas.mpl_connect("button_press_event", self._on_click)
        plt.show()

    def show_widgets(self):
        # display(
        #     widgets.VBox(
        #         [
        #             widgets.HBox(
        #                 [self.theta_s_slider, self.theta_b_slider, self.hc_slider]
        #             ),
        #             widgets.HBox(
        #                 [self.Vtransform_toggle, self.rx0_slider, self.N_slider]
        #             ),
        #             widgets.HBox([self.direction_toggle, self.length_slider]),
        #             widgets.HBox([self.i_idx_input, self.j_idx_input]),
        #             widgets.HBox([self.show_croco_button]),
        #             self.out,
        #         ]
        #     )
        # )

        display(widgets.VBox([self.editor_box, self.out]))

        self._update_profile_figure()
