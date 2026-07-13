from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks


SQRT_2PI = np.sqrt(2.0 * np.pi)


@dataclass
class FitResult:
    params: np.ndarray             # rows: N, Dg_um, sigma_g
    model_ln: np.ndarray
    residuals: np.ndarray
    rss: float
    rmse: float
    aic: float
    bic: float
    success: bool
    message: str
    nfev: int


def mode_dndln(d_um: np.ndarray, N: float, dg_um: float, sigma_g: float) -> np.ndarray:
    d = np.asarray(d_um, dtype=float)
    ls = np.log(sigma_g)
    return N / (SQRT_2PI * ls) * np.exp(
        -0.5 * (np.log(d / dg_um) / ls) ** 2
    )


def multimode_dndln(d_um: np.ndarray, params: np.ndarray) -> np.ndarray:
    out = np.zeros_like(np.asarray(d_um, dtype=float))
    for N, dg, sg in np.asarray(params, dtype=float):
        out += mode_dndln(d_um, N, dg, sg)
    return out


def distribution_from_number(
    d_um: np.ndarray,
    dndln: np.ndarray,
    kind: str,
    density_g_cm3: float = 1.0,
) -> np.ndarray:
    """Return a derived distribution per ln(D)."""
    d_um = np.asarray(d_um, dtype=float)
    dndln = np.asarray(dndln, dtype=float)
    if kind == "Number":
        return dndln
    if kind == "Surface area":
        return dndln * np.pi * d_um**2
    if kind == "Volume":
        return dndln * (np.pi / 6.0) * d_um**3
    if kind == "Mass":
        # um^3 * g cm^-3; 1 um^3 = 1e-12 cm^3
        return dndln * (np.pi / 6.0) * d_um**3 * density_g_cm3 * 1e-12
    raise ValueError(f"Unknown distribution kind: {kind}")


def transform_to_internal(params: np.ndarray) -> np.ndarray:
    p = np.asarray(params, dtype=float)
    z = np.empty_like(p)
    z[:, 0] = np.log(p[:, 0])
    z[:, 1] = np.log(p[:, 1])
    z[:, 2] = np.log(p[:, 2] - 1.0)
    return z.ravel()


def transform_from_internal(z: np.ndarray) -> np.ndarray:
    q = np.asarray(z, dtype=float).reshape(-1, 3)
    p = np.empty_like(q)
    p[:, 0] = np.exp(q[:, 0])
    p[:, 1] = np.exp(q[:, 1])
    p[:, 2] = 1.0 + np.exp(q[:, 2])
    return p


def bounds_to_internal(lower: np.ndarray, upper: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    lo = np.asarray(lower, dtype=float).copy()
    hi = np.asarray(upper, dtype=float).copy()
    lo[:, 0:2] = np.maximum(lo[:, 0:2], np.finfo(float).tiny)
    hi[:, 0:2] = np.maximum(hi[:, 0:2], lo[:, 0:2] * (1.0 + 1e-12))
    lo[:, 2] = np.maximum(lo[:, 2], 1.000001)
    hi[:, 2] = np.maximum(hi[:, 2], lo[:, 2] + 1e-6)

    zlo = np.empty_like(lo)
    zhi = np.empty_like(hi)
    zlo[:, 0] = np.log(lo[:, 0])
    zlo[:, 1] = np.log(lo[:, 1])
    zlo[:, 2] = np.log(lo[:, 2] - 1.0)
    zhi[:, 0] = np.log(hi[:, 0])
    zhi[:, 1] = np.log(hi[:, 1])
    zhi[:, 2] = np.log(hi[:, 2] - 1.0)
    return zlo.ravel(), zhi.ravel()


def automatic_guesses(d_um: np.ndarray, y_ln: np.ndarray, n_modes: int) -> np.ndarray:
    d = np.asarray(d_um, dtype=float)
    y = np.maximum(np.asarray(y_ln, dtype=float), 0.0)
    order = np.argsort(d)
    d, y = d[order], y[order]
    x = np.log(d)

    # Smooth in log-diameter using a short Gaussian-like kernel.
    width = max(3, min(21, (len(y) // 15) * 2 + 1))
    grid = np.arange(width) - width // 2
    scale = max(width / 5.0, 1.0)
    kernel = np.exp(-0.5 * (grid / scale) ** 2)
    kernel /= kernel.sum()
    smooth = np.convolve(y, kernel, mode="same")

    prominence = max(float(np.nanmax(smooth)) * 0.025, np.finfo(float).tiny)
    peaks, props = find_peaks(smooth, prominence=prominence)
    if peaks.size:
        ranked = peaks[np.argsort(smooth[peaks])[::-1]]
        selected = list(ranked[:n_modes])
    else:
        selected = []

    if len(selected) < n_modes:
        # Fill missing modes at evenly spaced log-diameter quantiles.
        extra_x = np.linspace(x.min(), x.max(), n_modes + 2)[1:-1]
        for target in extra_x:
            idx = int(np.argmin(np.abs(x - target)))
            if idx not in selected:
                selected.append(idx)
            if len(selected) == n_modes:
                break

    selected = np.array(sorted(selected[:n_modes]), dtype=int)
    dx = np.gradient(x)
    total_n = max(float(np.sum(y * dx)), np.nanmax(y) * max(x.ptp(), 1.0) / n_modes)
    areas = np.maximum(smooth[selected], np.nanmax(smooth) * 1e-4)
    areas = areas / areas.sum()

    guesses = np.zeros((n_modes, 3))
    guesses[:, 0] = total_n * areas
    guesses[:, 1] = d[selected]

    # Estimate sigma from local half-height; use a safe default when unresolved.
    for j, idx in enumerate(selected):
        half = smooth[idx] * 0.5
        left = idx
        right = idx
        while left > 0 and smooth[left] > half:
            left -= 1
        while right < len(smooth) - 1 and smooth[right] > half:
            right += 1
        fwhm_ln = max(x[right] - x[left], 0.25)
        guesses[j, 2] = np.clip(np.exp(fwhm_ln / 2.35482), 1.12, 3.0)

    return guesses


def fit_modes(
    d_um: np.ndarray,
    y_ln: np.ndarray,
    initial: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    *,
    objective: str = "Log",
    starts: int = 25,
    floor_fraction: float = 1e-6,
    weight_by_spacing: bool = True,
    seed: int | None = 12345,
) -> FitResult:
    d = np.asarray(d_um, dtype=float)
    y = np.asarray(y_ln, dtype=float)
    good = np.isfinite(d) & np.isfinite(y) & (d > 0) & (y >= 0)
    d, y = d[good], y[good]
    order = np.argsort(d)
    d, y = d[order], y[order]

    threshold = max(np.nanmax(y) * floor_fraction, np.finfo(float).tiny)
    mask = y >= threshold if objective == "Log" else y > 0
    if mask.sum() < max(5, 3 * len(initial) + 1):
        mask = y > 0
    df, yf = d[mask], y[mask]

    if weight_by_spacing and len(df) > 2:
        spacing = np.gradient(np.log(df))
        weights = np.sqrt(spacing / np.nanmedian(spacing))
        weights = np.clip(weights, 0.2, 5.0)
    else:
        weights = np.ones_like(df)

    zlo, zhi = bounds_to_internal(lower, upper)
    z0 = np.clip(transform_to_internal(initial), zlo + 1e-10, zhi - 1e-10)

    if objective == "Log":
        target = np.log10(np.maximum(yf, threshold))

        def residual(z):
            model = multimode_dndln(df, transform_from_internal(z))
            return (np.log10(np.maximum(model, threshold)) - target) * weights
    else:
        scale = max(np.nanmax(yf), np.finfo(float).tiny)

        def residual(z):
            model = multimode_dndln(df, transform_from_internal(z))
            return ((model - yf) / scale) * weights

    rng = np.random.default_rng(seed)
    best = None
    total_starts = max(1, int(starts))
    for k in range(total_starts):
        if k == 0:
            zk = z0
        else:
            # Mostly sample near the current guess, occasionally across all bounds.
            if rng.random() < 0.75:
                span = zhi - zlo
                zk = np.clip(z0 + rng.normal(0.0, 0.18, z0.size) * span, zlo, zhi)
            else:
                zk = rng.uniform(zlo, zhi)
        result = least_squares(
            residual, zk, bounds=(zlo, zhi),
            method="trf", x_scale="jac",
            ftol=1e-10, xtol=1e-10, gtol=1e-10,
            max_nfev=30000,
        )
        rss = float(np.sum(result.fun**2))
        if best is None or rss < best[0]:
            best = (rss, result)

    rss, result = best
    params = transform_from_internal(result.x)
    params = params[np.argsort(params[:, 1])]
    model_all = multimode_dndln(d, params)

    if objective == "Log":
        residual_all = np.log10(np.maximum(model_all, threshold)) - np.log10(np.maximum(y, threshold))
    else:
        residual_all = model_all - y

    n = int(mask.sum())
    kpar = int(3 * len(params))
    rmse = float(np.sqrt(rss / max(n, 1)))
    safe_rss = max(rss, np.finfo(float).tiny)
    aic = float(n * np.log(safe_rss / n) + 2 * kpar)
    bic = float(n * np.log(safe_rss / n) + kpar * np.log(n))

    # Return model in original sorted/good-data order.
    return FitResult(
        params=params,
        model_ln=model_all,
        residuals=residual_all,
        rss=rss,
        rmse=rmse,
        aic=aic,
        bic=bic,
        success=bool(result.success),
        message=str(result.message),
        nfev=int(result.nfev),
    )
