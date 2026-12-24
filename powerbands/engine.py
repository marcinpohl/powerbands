"""Engine breathing, charge path, and fuel-to-power models (SI units, pressures in kPa)."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.interpolate import RegularGridInterpolator

R_AIR = 287.05  # J/(kg*K)
GAMMA_AIR = 1.4
CP_AIR = 1005.0  # J/(kg*K)


@dataclass(frozen=True)
class AmbientSpec:
    """Ambient and intake inlet conditions (pressures in kPa)."""

    p_amb_kpa: float = 101.325  # kPa (ambient absolute pressure)
    t_amb: float = 293.15  # K (20 C)
    dp_inlet_kpa: float = 3.0  # kPa (compressor inlet depression)

    @property
    def p1c_kpa(self) -> float:
        """Compressor inlet absolute pressure [kPa]."""
        return self.p_amb_kpa - self.dp_inlet_kpa

    @property
    def t1(self) -> float:
        return self.t_amb


@dataclass(frozen=True)
class ChargePathSpec:
    """Intercooler and cold-side plumbing parameters (pressures in kPa)."""

    ic_effectiveness: float = 0.78  # 0-1
    dp_cold_kpa: float = 7.0  # kPa (cold-side intercooler + piping pressure drop)


@dataclass(frozen=True)
class FuelSpec:
    """Fuel and combustion conversion parameters."""

    afr_stoich: float = 14.7
    lhv_j_per_kg: float = 43.0e6  # J/kg
    lambda_wot: float = 0.84  # rich WOT calibration
    bsfc_kg_per_kwh: float = 0.325  # brake specific fuel consumption

    @property
    def brake_thermal_efficiency(self) -> float:
        return 3.6e6 / (self.bsfc_kg_per_kwh * self.lhv_j_per_kg)


@dataclass(frozen=True)
class VEModel:
    """2-D volumetric efficiency surface eta_v(rpm, p_man_kpa).

    Attributes:
        rpm_grid: 1-D sorted engine speed breakpoints [rpm].
        map_kpa_grid: 1-D sorted manifold absolute pressure breakpoints [kPa].
        ve_table: 2-D VE table of shape (len(rpm_grid), len(map_kpa_grid)).
    """

    rpm_grid: np.ndarray
    map_kpa_grid: np.ndarray  # kPa
    ve_table: np.ndarray

    def __post_init__(self) -> None:
        expected = (len(self.rpm_grid), len(self.map_kpa_grid))
        if self.ve_table.shape != expected:
            raise ValueError(f"ve_table shape {self.ve_table.shape} does not match {expected}")

    def ve(self, rpm: float | np.ndarray, p_man_kpa: float | np.ndarray) -> float | np.ndarray:
        """Bilinearly interpolate volumetric efficiency at (rpm, p_man_kpa [kPa]), clamped to grid."""
        interp = RegularGridInterpolator(
            (self.rpm_grid, self.map_kpa_grid),
            self.ve_table,
            method="linear",
            bounds_error=False,
            fill_value=None,
        )
        rpm_clamped = np.clip(np.asarray(rpm, dtype=float), self.rpm_grid[0], self.rpm_grid[-1])
        map_clamped = np.clip(np.asarray(p_man_kpa, dtype=float), self.map_kpa_grid[0], self.map_kpa_grid[-1])
        pts = np.stack(np.broadcast_arrays(rpm_clamped, map_clamped), axis=-1)
        val = interp(pts)
        return float(val.item()) if np.ndim(rpm) == 0 and np.ndim(p_man_kpa) == 0 else val


def default_3l_i6_ve() -> VEModel:
    """Detailed 2-D VE surface (RPM x MAP [kPa]) for a 3.0L 24v DOHC inline-6.

    Denser breakpoints in the 1000-4500 rpm and 30-200 kPa spool-up region.
    """
    rpm = np.array(
        [
            1000, 1250, 1500, 1750, 2000, 2250, 2500, 2750,
            3000, 3250, 3500, 3750, 4000, 4250, 4500,
            5000, 5500, 6000, 6500, 7000, 7500,
        ],
        dtype=float,
    )
    map_kpa = np.array(
        [30.0, 50.0, 70.0, 85.0, 100.0, 115.0, 130.0, 150.0, 175.0, 200.0, 225.0, 250.0, 275.0, 300.0],
        dtype=float,  # kPa absolute
    )

    # 100 kPa NA WOT baseline across RPM (low-RPM port velocity taper -> 97% peak -> high-RPM taper)
    ve_100kpa = np.array(
        [
            0.720, 0.760, 0.800, 0.828, 0.850, 0.872, 0.890, 0.906,
            0.920, 0.931, 0.940, 0.948, 0.955, 0.961, 0.965,
            0.970, 0.970, 0.955, 0.930, 0.895, 0.855,
        ],
        dtype=float,
    )

    # Smooth, physically motivated MAP scaling:
    # - Vacuum (< 100 kPa): pumping/throttling loss increases at lower MAP and higher RPM
    # - Low-to-mid boost (100-200 kPa): positive scavenging/density-ratio effect
    # - High boost (> 200 kPa): exhaust backpressure taper, stronger at very low & very high RPM
    ve_table = np.zeros((len(rpm), len(map_kpa)), dtype=float)
    rpm_norm = (rpm - 4500.0) / 3000.0  # -1.17 at 1000 rpm, +1.0 at 7500 rpm
    for j, p_kpa in enumerate(map_kpa):
        if p_kpa < 100.0:
            vac_frac = (100.0 - p_kpa) / 70.0  # 0 at 100 kPa, 1 at 30 kPa
            mult = 1.0 - vac_frac * (0.11 + 0.03 * np.maximum(rpm_norm, 0.0))
        elif p_kpa <= 200.0:
            boost_frac = (p_kpa - 100.0) / 100.0  # 0 at 100 kPa, 1 at 200 kPa
            mult = 1.0 + 0.018 * boost_frac * (1.0 - 0.15 * np.abs(rpm_norm))
        else:
            over_frac = (p_kpa - 200.0) / 100.0  # 0 at 200 kPa, 1 at 300 kPa
            mult = 1.018 - over_frac * (0.015 + 0.025 * rpm_norm**2)
        ve_table[:, j] = np.clip(ve_100kpa * mult, 0.60, 1.05)

    return VEModel(rpm_grid=rpm, map_kpa_grid=map_kpa, ve_table=ve_table)


@dataclass(frozen=True)
class EngineSpec:
    """Four-stroke engine specification."""

    name: str
    displacement_m3: float
    redline_rpm: float
    ve_model: VEModel
    fuel: FuelSpec = FuelSpec()
    charge: ChargePathSpec = ChargePathSpec()

    def airflow_demand(self, rpm: float, p_man_kpa: float, t_man: float) -> float:
        """Engine air mass flow demand [kg/s] at (rpm, p_man_kpa [kPa], t_man [K])."""
        eta_v = float(self.ve_model.ve(rpm, p_man_kpa))
        # Convert p_man_kpa [kPa] -> Pa (* 1000.0) for ideal-gas density with R_AIR [J/(kg*K)]
        rho_man = (p_man_kpa * 1000.0) / (R_AIR * t_man)
        return eta_v * rho_man * self.displacement_m3 * (rpm / 120.0)

    def fuel_and_power(self, m_air: float, rpm: float) -> tuple[float, float, float]:
        """Compute (m_fuel [kg/s], brake_power [W], brake_torque [N*m])."""
        m_fuel = m_air / (self.fuel.lambda_wot * self.fuel.afr_stoich)
        # P_b = m_fuel / BSFC, converting BSFC from kg/kWh to kg/(W*s)
        bsfc_kg_per_ws = self.fuel.bsfc_kg_per_kwh / 3.6e6
        p_brake = m_fuel / bsfc_kg_per_ws
        omega = 2.0 * np.pi * rpm / 60.0
        torque = p_brake / max(omega, 1e-6)
        return m_fuel, p_brake, torque


def compressor_outlet_state(
    pr: float,
    eta_c: float,
    ambient: AmbientSpec,
    charge: ChargePathSpec,
) -> tuple[float, float, float]:
    """Compute (t2 [K], t_man [K], p_man_kpa [kPa]) from PR and compressor efficiency."""
    exp = (GAMMA_AIR - 1.0) / GAMMA_AIR
    t2 = ambient.t1 * (1.0 + (pr**exp - 1.0) / max(eta_c, 0.2))
    t_man = t2 - charge.ic_effectiveness * (t2 - ambient.t_amb)
    p_man_kpa = pr * ambient.p1c_kpa - charge.dp_cold_kpa  # kPa
    return t2, t_man, p_man_kpa


def compressor_shaft_power(m_air: float, pr: float, eta_c: float, t1: float) -> float:
    """Compressor shaft power required [W]."""
    exp = (GAMMA_AIR - 1.0) / GAMMA_AIR
    return m_air * CP_AIR * t1 * (pr**exp - 1.0) / max(eta_c, 0.2)
