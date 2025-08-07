import numpy as np
import contextlib
import os


def compute_rx0(h):
    """Compute rx0 roughness parameter."""
    return np.max(np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6))


def smooth_profile_line(
    hraw2d,
    xi_rho=None,
    eta_rho=None,
    mask_rho=None,
    i=None,
    j=None,
    direction=None,
    half_len=None,
    rfact=0.2,
    hraw1d=None,
):
    from Modules import toolsf

    """
    Smooths a bathymetry profile either from a full 2D grid or directly from a 1D profile.

    Parameters
    ----------
    hraw2d : 2D array or 1D array (ignored if hraw1d is provided)
    xi_rho, eta_rho : int
        Grid shape, only needed with hraw2d
    mask_rho : array, optional
        Same shape as input (2D or 1D), defaults to ones if not provided
    i, j : int
        Center index for profile
    direction : "Row" or "Column"
    half_len : int
        Profile half-length
    rfact : float
        Target rx0
    hraw1d : 1D array, optional
        Synthetic 1D profile

    Returns
    -------
    smoothed_profile : 1D array
    """

    if hraw1d is not None:
        h_profile = hraw1d.copy()

        with suppress_output():
            topo_smoothed = toolsf.lsmooth(
                h_profile, hraw1d.min(), hraw1d.max(), rfact, mask_rho
            )
            return topo_smoothed

    topo = hraw2d.copy()
    if direction == "Row":
        start = max(j - half_len, 0)
        end = min(j + half_len, xi_rho - 1)
        # h_profile = topo[i, start : end + 1]
        # mask_rho_profile = mask_rho[start : end + 1, j]
    else:
        start = max(i - half_len, 0)
        end = min(i + half_len, eta_rho - 1)
        # h_profile = topo[start : end + 1, j]
        # mask_rho_profile = mask_rho[start : end + 1, j]
    with suppress_output():
        topo_smoothed = toolsf.lsmooth(
            hraw2d, hraw2d.min(), hraw2d.max(), rfact, mask_rho
        )

    # return topo_smoothed.flatten()
    if direction == "Row":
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


def realistic_topo_NC():
    h = np.zeros(1000)
    h[:100] = np.linspace(0, 5, 100)  # plage
    h[100:300] = 20  # lagon
    h[300:320] = np.linspace(20, 1, 20)  # barrière
    h[320:520] = np.linspace(1, 4000, 200)  # tombant
    h[520:920] = 4000  # fond
    h[920:970] = np.linspace(4000, 60, 50)  # mont sous-marin
    h[970:] = np.linspace(60, 4000, 30)  # retour à l’abyssal
    return h
