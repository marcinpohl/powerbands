"""Compressor map representation and interpolation (SI units throughout)."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

LB_MIN_TO_KG_S = 0.00755987283


@dataclass(frozen=True)
class CompressorMap:
    """Steady-state turbocharger compressor map in SI units.

    Attributes:
        name: Human-readable model name.
        t_ref: Reference inlet temperature [K].
        p_ref_kpa: Reference inlet pressure [kPa].
        max_nc_rpm: Maximum corrected shaft speed [rpm].
        pr_grid: Pressure ratio breakpoints for surge/choke curves (dimensionless).
        surge_mc: Corrected mass flow [kg/s] along the surge line at `pr_grid`.
        choke_mc: Corrected mass flow [kg/s] along the choke line (58% eta) at `pr_grid`.
        center_pr: Pressure ratio of peak efficiency island center.
        center_mc_slope: Shift of peak-efficiency corrected flow with PR.
        peak_eta: Peak adiabatic compressor efficiency (0-1).
        is_representative: True if digitized/approximated rather than vendor CSV.
    """

    name: str
    t_ref: float
    p_ref_kpa: float  # kPa
    max_nc_rpm: float
    pr_grid: np.ndarray
    surge_mc: np.ndarray
    choke_mc: np.ndarray
    center_pr: float
    center_mc_base: float
    center_mc_slope: float
    peak_eta: float
    is_representative: bool = True

    def surge_flow(self, pr: float | np.ndarray) -> float | np.ndarray:
        """Corrected mass flow [kg/s] on the surge line at given PR."""
        return np.interp(pr, self.pr_grid, self.surge_mc)

    def choke_flow(self, pr: float | np.ndarray) -> float | np.ndarray:
        """Corrected mass flow [kg/s] on the choke line at given PR."""
        return np.interp(pr, self.pr_grid, self.choke_mc)

    def efficiency(self, mc: float | np.ndarray, pr: float | np.ndarray) -> float | np.ndarray:
        """Adiabatic compressor efficiency eta_c at (mc [kg/s], PR).

        Uses a smooth elliptical/quadratic falloff between the surge and choke
        boundaries anchored to 0.58 at both boundaries and `peak_eta` at the
        island center. Returns NaN outside [surge, choke] or PR range.
        """
        mc_arr = np.asarray(mc, dtype=float)
        pr_arr = np.asarray(pr, dtype=float)

        s_mc = self.surge_flow(pr_arr)
        c_mc = self.choke_flow(pr_arr)
        width = np.maximum(c_mc - s_mc, 1e-6)

        # Normalized horizontal position u in [-1, 1] relative to island center
        center_mc = self.center_mc_base + self.center_mc_slope * (pr_arr - self.center_pr)
        center_mc = np.clip(center_mc, s_mc + 0.15 * width, c_mc - 0.15 * width)

        half_left = np.maximum(center_mc - s_mc, 1e-6)
        half_right = np.maximum(c_mc - center_mc, 1e-6)
        u = np.where(mc_arr < center_mc, (mc_arr - center_mc) / half_left, (mc_arr - center_mc) / half_right)

        # Vertical normalized distance from peak efficiency PR
        v = (pr_arr - self.center_pr) / 1.45

        r2 = u**2 + 0.65 * v**2
        # At r2 = 1 (boundary), eta drops to ~0.58
        eta = self.peak_eta - (self.peak_eta - 0.58) * r2

        in_bounds = (
            (pr_arr >= self.pr_grid[0])
            & (pr_arr <= self.pr_grid[-1])
            & (mc_arr >= s_mc)
            & (mc_arr <= c_mc)
        )
        eta = np.where(in_bounds, np.clip(eta, 0.45, self.peak_eta), np.nan)
        return float(eta) if np.ndim(mc) == 0 and np.ndim(pr) == 0 else eta

    def corrected_speed_rpm(self, mc: float | np.ndarray, pr: float | np.ndarray) -> float | np.ndarray:
        """Approximate corrected shaft speed [rpm] from (mc, PR)."""
        mc_arr = np.asarray(mc, dtype=float)
        pr_arr = np.asarray(pr, dtype=float)
        # Empirically, tip speed / PR scales roughly as sqrt(PR - 1) + flow loading term
        pr_term = np.sqrt(np.maximum(pr_arr - 1.0, 0.0))
        nc = 42000.0 + 48000.0 * pr_term + 38000.0 * mc_arr
        return float(nc) if np.ndim(mc) == 0 and np.ndim(pr) == 0 else nc

    def surge_margin_flow(self, mc: float | np.ndarray, pr: float | np.ndarray) -> float | np.ndarray:
        """Flow-based surge margin SM = 1 - mc_surge(PR) / mc_op.

        Positive means right of the surge line.
        """
        s_mc = self.surge_flow(pr)
        return 1.0 - s_mc / np.maximum(mc, 1e-9)

    def to_corrected_flow(self, m_actual: float | np.ndarray, t1: float, p1_kpa: float) -> float | np.ndarray:
        """Convert actual mass flow [kg/s] to corrected flow [kg/s] (p1_kpa in kPa)."""
        theta = t1 / self.t_ref
        delta = p1_kpa / self.p_ref_kpa  # both in kPa
        return m_actual * np.sqrt(theta) / delta


def precision_60mm_pt6062_gen2() -> CompressorMap:
    """Representative Precision Turbo 60mm (PT6062 Gen 2 CEA, ~750 hp / 75 lb/min).

    Precision does not publish raw coordinate CSVs, so this is a representative
    60mm map anchored to the published ~75 lb/min (~0.567 kg/s) max flow and
    ~4.2 max PR envelope. Replace with digitized points for exact matching.
    """
    pr_grid = np.array([1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 3.5, 4.0, 4.2])
    surge_lb_min = np.array([4.0, 8.5, 13.5, 20.5, 28.5, 36.5, 45.0, 54.0, 58.0])
    choke_lb_min = np.array([56.0, 64.0, 70.0, 74.0, 75.5, 74.0, 70.5, 65.5, 62.5])

    return CompressorMap(
        name="Precision 60mm (PT6062 Gen 2 representative)",
        t_ref=298.15,  # K
        p_ref_kpa=101.325,  # kPa
        max_nc_rpm=142000.0,
        pr_grid=pr_grid,
        surge_mc=surge_lb_min * LB_MIN_TO_KG_S,
        choke_mc=choke_lb_min * LB_MIN_TO_KG_S,
        center_pr=2.55,
        center_mc_base=45.0 * LB_MIN_TO_KG_S,
        center_mc_slope=10.5 * LB_MIN_TO_KG_S,
        peak_eta=0.77,
        is_representative=True,
    )
