"""Operating-point solver and compressor-guided boost target optimizer."""

from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np

from powerbands.compressor import CompressorMap
from powerbands.drivetrain import DrivetrainSpec, VehicleSpec
from powerbands.engine import (
    GAMMA_AIR,
    R_AIR,
    AmbientSpec,
    EngineSpec,
    compressor_outlet_state,
    compressor_shaft_power,
)


@dataclass(frozen=True)
class OperatingPoint:
    """Solved steady-state operating point at (rpm, PR)."""

    rpm: float
    pr: float
    m_air: float  # kg/s
    m_c: float  # kg/s corrected
    eta_c: float
    nc_rpm: float
    surge_margin: float
    t2_k: float
    t_man_k: float
    p_man_kpa: float  # kPa absolute
    boost_kpa: float  # kPa gauge relative to p_amb_kpa
    comp_power_w: float
    brake_power_w: float
    brake_torque_nm: float
    in_bounds: bool
    limiting_factor: str = ""


def solve_operating_point(
    rpm: float,
    pr: float,
    engine: EngineSpec,
    comp: CompressorMap,
    ambient: AmbientSpec,
    max_iter: int = 10,
) -> OperatingPoint:
    """Close the operating point at fixed (rpm, PR) by iterating on eta_c."""
    eta_c = 0.72  # initial guess
    m_air = 0.0
    m_c = 0.0
    t2 = ambient.t1
    t_man = ambient.t_amb
    p_man_kpa = pr * ambient.p1c_kpa - engine.charge.dp_cold_kpa  # kPa

    for _ in range(max_iter):
        t2, t_man, p_man_kpa = compressor_outlet_state(pr, eta_c, ambient, engine.charge)
        m_air = engine.airflow_demand(rpm, p_man_kpa, t_man)
        m_c = float(comp.to_corrected_flow(m_air, ambient.t1, ambient.p1c_kpa))
        eta_new = float(comp.efficiency(m_c, pr))
        if np.isnan(eta_new):
            eta_c = np.nan
            break
        if abs(eta_new - eta_c) < 1e-4:
            eta_c = eta_new
            break
        eta_c = 0.5 * eta_c + 0.5 * eta_new

    in_bounds = not np.isnan(eta_c)
    eta_for_calc = eta_c if in_bounds else 0.55
    t2, t_man, p_man_kpa = compressor_outlet_state(pr, eta_for_calc, ambient, engine.charge)
    m_air = engine.airflow_demand(rpm, p_man_kpa, t_man)
    m_c = float(comp.to_corrected_flow(m_air, ambient.t1, ambient.p1c_kpa))
    nc_rpm = float(comp.corrected_speed_rpm(m_c, pr))
    sm = float(comp.surge_margin_flow(m_c, pr))
    comp_power = compressor_shaft_power(m_air, pr, eta_for_calc, ambient.t1)
    _, p_brake, torque = engine.fuel_and_power(m_air, rpm)

    return OperatingPoint(
        rpm=rpm,
        pr=pr,
        m_air=m_air,
        m_c=m_c,
        eta_c=eta_c,
        nc_rpm=nc_rpm,
        surge_margin=sm,
        t2_k=t2,
        t_man_k=t_man,
        p_man_kpa=p_man_kpa,
        boost_kpa=p_man_kpa - ambient.p_amb_kpa,  # kPa gauge
        comp_power_w=comp_power,
        brake_power_w=p_brake,
        brake_torque_nm=torque,
        in_bounds=in_bounds,
    )


def turbine_spool_ceiling_pr(rpm: float, max_target_pr: float, spool_mid_rpm: float = 3000.0) -> float:
    """Empirical turbine spool envelope: smooth logistic ramp for achievable PR at low RPM.

    In a full model this comes from a turbine map + wastegate law; here it prevents
    the prototype from assuming instant full boost at 1500 rpm.
    """
    # At 1500 rpm ~1.12 PR, at 3000 rpm ~50% of boost above 1.0, by 4000+ rpm ~full target
    frac = 1.0 / (1.0 + np.exp(-(rpm - spool_mid_rpm) / 420.0))
    return 1.05 + (max_target_pr - 1.05) * frac


def derive_boost_target(
    rpm_grid: np.ndarray,
    engine: EngineSpec,
    comp: CompressorMap,
    ambient: AmbientSpec,
    min_surge_margin: float = 0.12,
    max_pr_knock: float = 2.65,
    apply_spool_envelope: bool = True,
    spool_mid_rpm: float = 3000.0,
    mode: str = "max_boost",
) -> list[OperatingPoint]:
    """Derive a compressor-guided boost target PR(rpm) across `rpm_grid`.

    Args:
        mode:
            - "max_boost": highest feasible PR respecting surge margin, spool, and knock cap.
            - "efficiency_guided": balances brake power and compressor efficiency
              (maximizing P_brake * eta_c^2) to stay closer to the efficiency ridge
              during spool-up and avoid hugging the low-efficiency surge edge.
    """
    pr_candidates = np.linspace(1.05, min(max_pr_knock, float(comp.pr_grid[-1])), 100)

    # Vectorized fixed-point solve across all (rpm, pr) pairs at once
    rpm_col = np.asarray(rpm_grid, dtype=float)[:, None]  # (N_rpm, 1)
    pr_row = pr_candidates[None, :]  # (1, N_pr)
    exp = (GAMMA_AIR - 1.0) / GAMMA_AIR
    p_man_mat = pr_row * ambient.p1c_kpa - engine.charge.dp_cold_kpa  # (1, N_pr)
    eta_v_mat = engine.ve_model.ve(rpm_col, p_man_mat)  # (N_rpm, N_pr)

    eta_c = np.full((len(rpm_grid), len(pr_candidates)), 0.72, dtype=float)
    for _ in range(8):
        t2 = ambient.t1 * (1.0 + (pr_row**exp - 1.0) / np.maximum(eta_c, 0.2))
        t_man = t2 - engine.charge.ic_effectiveness * (t2 - ambient.t_amb)
        rho_man = (p_man_mat * 1000.0) / (R_AIR * t_man)
        m_air = eta_v_mat * rho_man * engine.displacement_m3 * (rpm_col / 120.0)
        m_c = comp.to_corrected_flow(m_air, ambient.t1, ambient.p1c_kpa)
        eta_new = comp.efficiency(m_c, pr_row)
        valid_step = ~np.isnan(eta_new)
        eta_c = np.where(valid_step, 0.5 * eta_c + 0.5 * eta_new, eta_c)

    # Final evaluation with converged eta_c
    t2 = ambient.t1 * (1.0 + (pr_row**exp - 1.0) / np.maximum(eta_c, 0.2))
    t_man = t2 - engine.charge.ic_effectiveness * (t2 - ambient.t_amb)
    rho_man = (p_man_mat * 1000.0) / (R_AIR * t_man)
    m_air = eta_v_mat * rho_man * engine.displacement_m3 * (rpm_col / 120.0)
    m_c = comp.to_corrected_flow(m_air, ambient.t1, ambient.p1c_kpa)
    eta_final = comp.efficiency(m_c, pr_row)
    nc_mat = comp.corrected_speed_rpm(m_c, pr_row)
    sm_mat = comp.surge_margin_flow(m_c, pr_row)

    results: list[OperatingPoint] = []
    for i, rpm in enumerate(rpm_grid):
        spool_cap = (
            turbine_spool_ceiling_pr(float(rpm), max_pr_knock, spool_mid_rpm=spool_mid_rpm)
            if apply_spool_envelope
            else max_pr_knock
        )
        feasible_mask = (
            (pr_candidates <= spool_cap)
            & (~np.isnan(eta_final[i]))
            & (sm_mat[i] >= min_surge_margin)
            & (nc_mat[i] <= comp.max_nc_rpm)
        )
        feasible_idx = np.flatnonzero(feasible_mask)

        if len(feasible_idx) > 0:
            if mode == "efficiency_guided":
                m_f_cand = m_air[i, feasible_idx] / (engine.fuel.lambda_wot * engine.fuel.afr_stoich)
                p_b_cand = m_f_cand / (engine.fuel.bsfc_kg_per_kwh / 3.6e6)
                scores = p_b_cand * (eta_final[i, feasible_idx] ** 2.0)
                j = int(feasible_idx[int(np.argmax(scores))])
            elif mode == "max_boost":
                j = int(feasible_idx[-1])
            else:
                raise ValueError(f"Unknown boost-target mode: {mode!r}")

            pr_sel = float(pr_candidates[j])
            sm_sel = float(sm_mat[i, j])
            nc_sel = float(nc_mat[i, j])

            if pr_sel >= max_pr_knock - 0.03:
                reason = "knock_cap"
            elif apply_spool_envelope and pr_sel >= spool_cap - 0.03:
                reason = "spool_limited"
            elif sm_sel <= min_surge_margin + 0.015:
                reason = "surge_margin"
            elif nc_sel >= comp.max_nc_rpm * 0.98:
                reason = "overspeed"
            elif mode == "efficiency_guided" and j != int(feasible_idx[-1]):
                reason = "efficiency_opt"
            else:
                reason = "feasible"

            m_air_sel = float(m_air[i, j])
            eta_sel = float(eta_final[i, j])
            _, p_brake, torque = engine.fuel_and_power(m_air_sel, float(rpm))
            results.append(
                OperatingPoint(
                    rpm=float(rpm),
                    pr=pr_sel,
                    m_air=m_air_sel,
                    m_c=float(m_c[i, j]),
                    eta_c=eta_sel,
                    nc_rpm=nc_sel,
                    surge_margin=sm_sel,
                    t2_k=float(t2[i, j]),
                    t_man_k=float(t_man[i, j]),
                    p_man_kpa=float(p_man_mat[0, j]),
                    boost_kpa=float(p_man_mat[0, j] - ambient.p_amb_kpa),
                    comp_power_w=compressor_shaft_power(m_air_sel, pr_sel, eta_sel, ambient.t1),
                    brake_power_w=p_brake,
                    brake_torque_nm=torque,
                    in_bounds=True,
                    limiting_factor=reason,
                )
            )
        else:
            pt = solve_operating_point(float(rpm), 1.05, engine, comp, ambient)
            reason = "spool_limited" if spool_cap < 1.15 else "surge_limited"
            results.append(
                OperatingPoint(
                    rpm=pt.rpm,
                    pr=pt.pr,
                    m_air=pt.m_air,
                    m_c=pt.m_c,
                    eta_c=pt.eta_c,
                    nc_rpm=pt.nc_rpm,
                    surge_margin=pt.surge_margin,
                    t2_k=pt.t2_k,
                    t_man_k=pt.t_man_k,
                    p_man_kpa=pt.p_man_kpa,
                    boost_kpa=pt.boost_kpa,
                    comp_power_w=pt.comp_power_w,
                    brake_power_w=pt.brake_power_w,
                    brake_torque_nm=pt.brake_torque_nm,
                    in_bounds=pt.in_bounds,
                    limiting_factor=reason,
                )
            )

    return results


@dataclass(frozen=True)
class AccelResult:
    """Simulated WOT acceleration metrics for a given final drive ratio."""

    final_drive: float
    t_0_100_s: float
    t_60_160_s: float
    t_100_200_s: float
    t_0_250_s: float
    t_quarter_mile_s: float
    trap_quarter_mile_kmh: float
    v_top_kmh: float
    num_shifts_to_250: int


def simulate_acceleration(
    locus: list[OperatingPoint],
    dt: DrivetrainSpec,
    veh: VehicleSpec,
    shift_time_s: float = 0.25,
    dt_step_s: float = 0.02,
    max_time_s: float = 35.0,
) -> AccelResult:
    """Simulate a WOT traction-clipped acceleration run from launch through all gears."""
    rpms = np.array([p.rpm for p in locus], dtype=float)
    torques = np.array([p.brake_torque_nm for p in locus], dtype=float)
    shift_rpm = float(rpms[-1])

    v_mps = 0.5  # rolling launch start [m/s]
    dist_m = 0.0
    t_s = 0.0
    gear_idx = 0
    shift_cooldown = 0.0
    num_shifts = 0

    t_60 = np.nan
    t_100 = np.nan
    t_160 = np.nan
    t_200 = np.nan
    t_250 = np.nan
    t_qm = np.nan
    v_qm = np.nan

    f_trac = veh.max_traction_force_n

    while t_s < max_time_s:
        if shift_cooldown > 0.0:
            # Coasting against road load during gearshift
            f_net = -float(veh.road_load_n(v_mps))
            shift_cooldown -= dt_step_s
        else:
            i_total = dt.gear_ratios[gear_idx] * dt.final_drive
            rpm_cur = (v_mps * 60.0 * i_total) / (2.0 * np.pi * dt.wheel_radius_m)

            if rpm_cur >= shift_rpm and gear_idx < len(dt.gear_ratios) - 1:
                gear_idx += 1
                num_shifts += 1
                shift_cooldown = shift_time_s
                continue

            if rpm_cur >= shift_rpm and gear_idx == len(dt.gear_ratios) - 1:
                # Hit redline in top gear
                break

            t_eng = float(np.interp(np.clip(rpm_cur, rpms[0], rpms[-1]), rpms, torques))
            f_wheel = float(dt.wheel_force_n(t_eng, gear_idx))
            f_net = min(f_wheel, f_trac) - float(veh.road_load_n(v_mps))
            if f_net <= 0.5 and v_mps > 20.0:
                break

        a_mps2 = f_net / veh.mass_kg
        v_mps = max(0.5, v_mps + a_mps2 * dt_step_s)
        dist_m += v_mps * dt_step_s
        t_s += dt_step_s

        v_kmh = v_mps * 3.6
        if np.isnan(t_60) and v_kmh >= 60.0:
            t_60 = t_s
        if np.isnan(t_100) and v_kmh >= 100.0:
            t_100 = t_s
        if np.isnan(t_160) and v_kmh >= 160.0:
            t_160 = t_s
        if np.isnan(t_200) and v_kmh >= 200.0:
            t_200 = t_s
        if np.isnan(t_250) and v_kmh >= 250.0:
            t_250 = t_s
            shifts_to_250 = num_shifts
        if np.isnan(t_qm) and dist_m >= 402.336:
            t_qm = t_s
            v_qm = v_kmh

    if np.isnan(t_250):
        shifts_to_250 = num_shifts

    return AccelResult(
        final_drive=dt.final_drive,
        t_0_100_s=float(t_100),
        t_60_160_s=float(t_160 - t_60) if not (np.isnan(t_60) or np.isnan(t_160)) else np.nan,
        t_100_200_s=float(t_200 - t_100) if not (np.isnan(t_100) or np.isnan(t_200)) else np.nan,
        t_0_250_s=float(t_250),
        t_quarter_mile_s=float(t_qm),
        trap_quarter_mile_kmh=float(v_qm),
        v_top_kmh=float(v_mps * 3.6),
        num_shifts_to_250=shifts_to_250,
    )


def sweep_final_drive(
    locus: list[OperatingPoint],
    dt_base: DrivetrainSpec,
    veh: VehicleSpec,
    final_drives: np.ndarray,
    shift_time_s: float = 0.25,
) -> list[AccelResult]:
    """Evaluate acceleration metrics across a range of final drive ratios."""
    return [
        simulate_acceleration(
            locus=locus,
            dt=replace(dt_base, final_drive=float(i_f)),
            veh=veh,
            shift_time_s=shift_time_s,
        )
        for i_f in final_drives
    ]
