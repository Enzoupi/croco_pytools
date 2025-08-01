import numpy as np
import contextlib
import os


def compute_rx0(h):
    """Compute rx0 roughness parameter."""
    return np.max(np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6))


def smooth_profile_line(self, h_profile):
    from Modules import toolsf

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
