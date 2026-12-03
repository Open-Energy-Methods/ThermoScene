"""Band radiometry for an uncooled LWIR camera and the thermography measurement equation.

Units: wavelength in metres, temperature in kelvin, spectral radiance in W m^-2 sr^-1 m^-1,
band radiance in W m^-2 sr^-1.
"""
from __future__ import annotations

import numpy as np

H = 6.62607015e-34          # Planck constant, J s (exact, SI 2019)
C = 299792458.0             # speed of light, m/s (exact)
KB = 1.380649e-23           # Boltzmann constant, J/K (exact)
SIGMA = 2 * np.pi ** 5 * KB ** 4 / (15 * H ** 3 * C ** 2)   # Stefan-Boltzmann, W m^-2 K^-4
C1L = 2 * H * C ** 2        # first radiation constant for radiance, W m^2 sr^-1
C2 = H * C / KB             # second radiation constant, m K

LWIR_BAND = (8e-6, 14e-6)   # nominal uncooled-microbolometer band


def planck_radiance(lam, T):
    """Spectral blackbody radiance L_lambda(lam, T)."""
    lam = np.asarray(lam, dtype=float)
    T = np.asarray(T, dtype=float)
    x = C2 / (lam * T)
    with np.errstate(over="ignore"):
        return C1L / lam ** 5 / np.expm1(x)


def planck_radiance_dT(lam, T):
    """Derivative of spectral radiance with respect to temperature."""
    lam = np.asarray(lam, dtype=float)
    T = np.asarray(T, dtype=float)
    x = C2 / (lam * T)
    with np.errstate(over="ignore"):
        ex = np.exp(-x)
        return C1L / lam ** 5 * x / T / (np.expm1(x) * (1.0 - ex))


def blackbody_fraction(lam_T, nterms=400):
    """Fraction of total blackbody emission below lam*T, F(0 -> lam T), from the exact series
    F = (15/pi^4) sum_n exp(-n z)/n (z^3 + 3 z^2/n + 6 z/n^2 + 6/n^3),  z = C2/(lam T).
    Independent of the quadrature used for band radiance, so it serves as a check on it."""
    z = C2 / np.asarray(lam_T, dtype=float)
    n = np.arange(1, nterms + 1)[:, None]
    zz = np.atleast_1d(z)[None, :]
    terms = np.exp(-n * zz) / n * (zz ** 3 + 3 * zz ** 2 / n + 6 * zz / n ** 2 + 6 / n ** 3)
    out = 15 / np.pi ** 4 * terms.sum(axis=0)
    return out.reshape(np.shape(z)) if np.ndim(z) else float(out[0])


class Band:
    """A spectral band with an optional relative spectral response, integrated by Gauss-Legendre."""

    def __init__(self, lam_lo=LWIR_BAND[0], lam_hi=LWIR_BAND[1], n=96, response=None):
        self.lam_lo, self.lam_hi = float(lam_lo), float(lam_hi)
        x, w = np.polynomial.legendre.leggauss(n)
        self.lam = 0.5 * (lam_hi - lam_lo) * x + 0.5 * (lam_hi + lam_lo)
        self.w = 0.5 * (lam_hi - lam_lo) * w
        if response is not None:                       # callable or (lam, r) table
            r = response(self.lam) if callable(response) else np.interp(self.lam, *response)
            self.w = self.w * np.asarray(r, dtype=float)
        self._lut = None

    def radiance(self, T):
        """Band radiance of a blackbody at T (any shape)."""
        T = np.asarray(T, dtype=float)
        if T.ndim == 0:
            return float(planck_radiance(self.lam, T) @ self.w)
        return self._chunked(planck_radiance, T)

    def _chunked(self, fn, T, chunk=65536):
        flat = T.reshape(-1)
        out = np.empty(flat.shape)
        for i in range(0, flat.size, chunk):
            out[i:i + chunk] = fn(self.lam[:, None], flat[None, i:i + chunk]).T @ self.w
        return out.reshape(T.shape)

    def radiance_dT(self, T):
        T = np.asarray(T, dtype=float)
        if T.ndim == 0:
            return float(planck_radiance_dT(self.lam, T) @ self.w)
        return self._chunked(planck_radiance_dT, T)

    # ------------------------------------------------------------------ fast lookup and inversion
    def lut(self, T_min=150.0, T_max=1200.0, n=4096):
        if self._lut is None or self._lut[0][0] != T_min or self._lut[0][-1] != T_max:
            Tg = np.linspace(T_min, T_max, n)
            self._lut = (Tg, self.radiance(Tg))
        return self._lut

    def radiance_fast(self, T):
        """Band radiance by table interpolation (what a real-time renderer would use)."""
        Tg, Lg = self.lut()
        return np.interp(T, Tg, Lg)

    def temperature(self, L, newton=3):
        """Invert band radiance to blackbody (brightness) temperature: table guess + Newton."""
        Tg, Lg = self.lut()
        L = np.asarray(L, dtype=float)
        T = np.interp(L, Lg, Tg)
        for _ in range(newton):
            T = T - (self.radiance(T) - L) / self.radiance_dT(T)
        return T


DEFAULT_BAND = Band()


# ---------------------------------------------------------------------- measurement equation
def sensor_radiance(T_obj, eps, T_refl, tau=1.0, T_atm=None, band=DEFAULT_BAND):
    """Radiance reaching the camera: eps tau L(T_obj) + (1-eps) tau L(T_refl) + (1-tau) L(T_atm).
    This is the standard thermography measurement equation (as in FLIR camera manuals)."""
    L_atm = 0.0 if T_atm is None else band.radiance(T_atm)
    return (eps * tau * band.radiance(T_obj) + (1 - eps) * tau * band.radiance(T_refl)
            + (1 - tau) * L_atm)


def apparent_temperature(L_sensor, eps_set, T_refl_set, tau_set=1.0, T_atm_set=None, band=DEFAULT_BAND):
    """Temperature a camera reports for radiance L_sensor, given its emissivity, reflected-temperature,
    transmission and atmosphere settings (inverse of sensor_radiance)."""
    L_atm = 0.0 if T_atm_set is None else band.radiance(T_atm_set)
    L_obj = (np.asarray(L_sensor) - (1 - eps_set) * tau_set * band.radiance(T_refl_set)
             - (1 - tau_set) * L_atm) / (eps_set * tau_set)
    return band.temperature(L_obj)


def emissivity_from_reading(T_app, eps_set, T_refl_set, T_true, T_refl_true=None, band=DEFAULT_BAND):
    """Surface emissivity implied by a camera reading T_app (taken with setting eps_set and
    reflected-temperature setting T_refl_set) of a surface whose true temperature is T_true,
    with true reflected background T_refl_true (defaults to the camera setting). tau = 1."""
    T_refl_true = T_refl_set if T_refl_true is None else T_refl_true
    L_meas = eps_set * band.radiance(T_app) + (1 - eps_set) * band.radiance(T_refl_set)
    L_r = band.radiance(T_refl_true)
    return (L_meas - L_r) / (band.radiance(T_true) - L_r)
