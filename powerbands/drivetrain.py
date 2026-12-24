"""Drivetrain, vehicle road-load, traction limit, and per-gear band calculations."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

G_ACCEL = 9.80665


@dataclass(frozen=True)
class DrivetrainSpec:
    """Gearbox and axle parameters."""

    gear_ratios: tuple[float, ...]
    final_drive: float
    wheel_radius_m: float
    efficiency: float

    def road_speed_mps(self, rpm: float | np.ndarray, gear_idx: int) -> float | np.ndarray:
        """Vehicle road speed [m/s] at given engine RPM and 0-based gear index."""
        i_g = self.gear_ratios[gear_idx]
        return (2.0 * np.pi * self.wheel_radius_m * np.asarray(rpm, dtype=float)) / (
            60.0 * i_g * self.final_drive
        )

    def wheel_force_n(self, brake_torque_nm: float | np.ndarray, gear_idx: int) -> float | np.ndarray:
        """Tractive force at the driven wheels [N]."""
        i_g = self.gear_ratios[gear_idx]
        return self.efficiency * np.asarray(brake_torque_nm, dtype=float) * i_g * self.final_drive / self.wheel_radius_m

    def shift_entry_rpm(self, shift_rpm: float, gear_idx: int, idle_rpm: float = 1200.0) -> float:
        """Engine RPM after upshifting into `gear_idx` (0-based)."""
        if gear_idx == 0:
            return idle_rpm
        return shift_rpm * (self.gear_ratios[gear_idx] / self.gear_ratios[gear_idx - 1])


@dataclass(frozen=True)
class VehicleSpec:
    """Vehicle mass, aero, rolling resistance, and traction parameters."""

    mass_kg: float = 1520.0
    cda_m2: float = 0.68
    c_rr: float = 0.011
    driven_weight_fraction: float = 0.52  # RWD with modest longitudinal load transfer
    tire_mu: float = 0.90

    def road_load_n(self, speed_mps: float | np.ndarray, rho_air: float = 1.20) -> float | np.ndarray:
        """Aerodynamic drag + rolling resistance [N]."""
        v = np.asarray(speed_mps, dtype=float)
        return self.mass_kg * G_ACCEL * self.c_rr + 0.5 * rho_air * self.cda_m2 * v**2

    @property
    def max_traction_force_n(self) -> float:
        """Approximate tire traction limit [N]."""
        return self.tire_mu * self.mass_kg * G_ACCEL * self.driven_weight_fraction


def default_6mt_rwd() -> tuple[DrivetrainSpec, VehicleSpec]:
    """Getrag V160 6-speed manual RWD setup (JDM 3.266 final drive; US/Export is 3.133)."""
    dt = DrivetrainSpec(
        gear_ratios=(3.827, 2.360, 1.685, 1.312, 1.000, 0.793),
        final_drive=3.266,  # JDM V160 diff (US/Export spec: 3.133)
        wheel_radius_m=0.325,
        efficiency=0.85,
    )
    veh = VehicleSpec()
    return dt, veh
