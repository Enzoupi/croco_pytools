import numpy as np
import contextlib
import os


def compute_rx(h, msk, profile_indices=None):
    """
    Calcule rx local soit sur un profil donné, soit sur toute la grille.

    h: bathymétrie 2D numpy array (shape (ncy, ncx))
    msk: masque 2D numpy array (int)
    profile_indices: optional list of (i,j) tuples pour le profil, ordonné

    Retourne:
    - Si profil donné: numpy array des rx pour chaque point du profil
    - Sinon: matrice 2D rx_max globale (même shape que h)
    """

    if h.ndim == 1:
        return np.max(np.abs(np.diff(h)) / (h[:-1] + h[1:] + 1e-6))
    else:

        ncy, ncx = h.shape

        if profile_indices is not None:
            # Calcul sur profil 1D
            n = len(profile_indices)
            rx_edges = np.full(n - 1, np.nan)

            for k in range(n - 1):
                i1, j1 = profile_indices[k]
                i2, j2 = profile_indices[k + 1]

                if msk[j1, i1] > 0 and msk[j2, i2] > 0:
                    denom = h[j1, i1] + h[j2, i2]
                    if denom > 0:
                        rx_edges[k] = abs(h[j2, i2] - h[j1, i1]) / denom

            rx_local = np.full(n, np.nan)
            for k in range(n):
                vals = []
                if k > 0 and not np.isnan(rx_edges[k - 1]):
                    vals.append(rx_edges[k - 1])
                if k < n - 1 and not np.isnan(rx_edges[k]):
                    vals.append(rx_edges[k])
                if vals:
                    rx_local[k] = max(vals)

            return rx_local

        else:
            # Calcul global 2D (max rx autour de chaque point)
            max_rx0 = np.full((ncy, ncx), np.nan)

            for j in range(ncy):
                for i in range(ncx):
                    rx0_vals = []

                    # Voisin Ouest
                    if i > 0 and msk[j, i] > 0 and msk[j, i - 1] > 0:
                        denom = h[j, i] + h[j, i - 1]
                        if denom > 0:
                            rx0_vals.append(abs(h[j, i] - h[j, i - 1]) / denom)

                    # Voisin Est
                    if i < ncx - 1 and msk[j, i] > 0 and msk[j, i + 1] > 0:
                        denom = h[j, i] + h[j, i + 1]
                        if denom > 0:
                            rx0_vals.append(abs(h[j, i] - h[j, i + 1]) / denom)

                    # Voisin Nord
                    if j > 0 and msk[j, i] > 0 and msk[j - 1, i] > 0:
                        denom = h[j, i] + h[j - 1, i]
                        if denom > 0:
                            rx0_vals.append(abs(h[j, i] - h[j - 1, i]) / denom)

                    # Voisin Sud
                    if j < ncy - 1 and msk[j, i] > 0 and msk[j + 1, i] > 0:
                        denom = h[j, i] + h[j + 1, i]
                        if denom > 0:
                            rx0_vals.append(abs(h[j, i] - h[j + 1, i]) / denom)

                    if rx0_vals:
                        max_rx0[j, i] = max(rx0_vals)

            return max_rx0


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


def flat_bathymetry(npts=100, depth=4000):
    """
    Génère un profil 1D de bathymétrie parfaitement plat.

    Paramètres
    ----------
    npts : int
        Nombre de points.
    depth : float
        Profondeur constante du fond (en mètres).

    Retour
    -------
    h : ndarray de shape (npts,)
        Profil de bathymétrie plat.
    """
    return np.full(npts, depth, dtype=float)
