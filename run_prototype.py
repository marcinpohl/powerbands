"""Run the 3.0L I6 + Precision 60mm compressor-guided powerband prototype."""

from __future__ import annotations

from pathlib import Path
import numpy as np

from powerbands.compressor import LB_MIN_TO_KG_S, precision_60mm_pt6062_gen2
from powerbands.drivetrain import default_6mt_rwd
from powerbands.engine import AmbientSpec, EngineSpec, default_3l_i6_ve
from powerbands.plotting import (
    plot_annotated_compressor_map,
    plot_compressor_map_on_ve_axes,
    plot_dyno_and_boost,
    plot_final_drive_optimization,
    plot_per_gear_powerband,
    plot_ve_surface,
)
from powerbands.solver import derive_boost_target, sweep_final_drive


def main() -> None:
    comp = precision_60mm_pt6062_gen2()
    engine = EngineSpec(
        name="3.0L 24v Inline-6",
        displacement_m3=0.0030,
        redline_rpm=7200.0,
        ve_model=default_3l_i6_ve(),
    )
    ambient = AmbientSpec()
    dt, veh = default_6mt_rwd()

    rpm_grid = np.arange(1500.0, 7400.0, 250.0)
    locus = derive_boost_target(
        rpm_grid=rpm_grid,
        engine=engine,
        comp=comp,
        ambient=ambient,
        min_surge_margin=0.12,
        max_pr_knock=2.65,  # ~165 kPa / ~24 psi gauge max pump/E85-blend target
        apply_spool_envelope=True,
        spool_mid_rpm=3000.0,
        mode="max_boost",
    )
    eff_locus = derive_boost_target(
        rpm_grid=rpm_grid,
        engine=engine,
        comp=comp,
        ambient=ambient,
        min_surge_margin=0.12,
        max_pr_knock=2.65,
        apply_spool_envelope=True,
        spool_mid_rpm=3000.0,
        mode="efficiency_guided",
    )

    out_dir = Path(__file__).resolve().parent / "output"
    out_dir.mkdir(exist_ok=True)

    map_path = out_dir / "compressor_map.png"
    map_ve_path = out_dir / "compressor_map_ve_axes.png"
    dyno_path = out_dir / "dyno_and_boost.png"
    gear_path = out_dir / "per_gear_powerband.png"
    ve_path = out_dir / "ve_surface.png"

    plot_annotated_compressor_map(comp, engine, ambient, locus, map_path, min_surge_margin=0.12, dt=dt)
    plot_compressor_map_on_ve_axes(comp, engine, ambient, locus, map_ve_path, min_surge_margin=0.12, eff_locus=eff_locus)
    plot_dyno_and_boost(locus, dt, engine, dyno_path, eff_locus=eff_locus)
    plot_per_gear_powerband(locus, dt, veh, engine, gear_path)
    plot_ve_surface(engine.ve_model, engine.name, ve_path)

    # Final drive optimization sweep
    fd_grid = np.linspace(2.80, 4.50, 35)
    fd_results = sweep_final_drive(locus, dt, veh, fd_grid, shift_time_s=0.25)
    valid_250 = [r for r in fd_results if not np.isnan(r.t_0_250_s)]
    best_250 = min(valid_250, key=lambda r: r.t_0_250_s)
    best_60_160 = min(fd_results, key=lambda r: r.t_60_160_s)
    best_qm = min(fd_results, key=lambda r: r.t_quarter_mile_s)
    fd_opt_path = out_dir / "final_drive_optimization.png"
    plot_final_drive_optimization(fd_results, dt.final_drive, best_250.final_drive, fd_opt_path)

    print(f"Compressor: {comp.name}")
    print(f"Engine:     {engine.name} ({engine.displacement_m3*1000:.1f} L)")
    print(f"Ambient:    {ambient.t_amb - 273.15:.1f} C, {ambient.p_amb_kpa:.1f} kPa")
    print()
    header = (
        f"{'RPM':>5} | {'PR':>4} | {'Boost':>7} | {'m_c':>13} | {'eta_c':>5} | "
        f"{'SM':>5} | {'T_man':>6} | {'Brake':>8} | {'Wheel':>8} | {'Torque':>7} | {'Limiter'}"
    )
    print(header)
    print("-" * len(header))
    for p in locus:
        m_lb = p.m_c / LB_MIN_TO_KG_S
        p_b_kw = p.brake_power_w / 1000.0
        p_w_kw = p_b_kw * dt.efficiency
        eta_str = f"{p.eta_c*100:4.1f}%" if not np.isnan(p.eta_c) else "  n/a"
        print(
            f"{int(p.rpm):5d} | {p.pr:4.2f} | {p.boost_kpa:5.1f}kP | "
            f"{p.m_c:5.3f} ({m_lb:4.1f}) | {eta_str} | {p.surge_margin*100:4.1f}% | "
            f"{p.t_man_k - 273.15:5.1f}C | {p_b_kw:6.1f}kW | {p_w_kw:6.1f}kW | "
            f"{p.brake_torque_nm:5.0f}Nm | {p.limiting_factor}"
        )

    peak_b = max(locus, key=lambda x: x.brake_power_w)
    peak_t = max(locus, key=lambda x: x.brake_torque_nm)
    print()
    print(
        f"Peak brake power:  {peak_b.brake_power_w/1000:.1f} kW "
        f"({peak_b.brake_power_w/745.7:.0f} hp) @ {int(peak_b.rpm)} rpm"
    )
    print(
        f"Peak wheel power:  {peak_b.brake_power_w*dt.efficiency/1000:.1f} kW "
        f"({peak_b.brake_power_w*dt.efficiency/745.7:.0f} whp) @ {int(peak_b.rpm)} rpm"
    )
    print(f"Peak brake torque: {peak_t.brake_torque_nm:.0f} N·m @ {int(peak_t.rpm)} rpm")
    baseline_res = sweep_final_drive(locus, dt, veh, np.array([dt.final_drive]), shift_time_s=0.25)[0]
    print()
    print(
        f"V160 stock ({dt.final_drive:.3f}): 0-100={baseline_res.t_0_100_s:.2f}s, "
        f"60-160={baseline_res.t_60_160_s:.2f}s, 100-200={baseline_res.t_100_200_s:.2f}s, "
        f"0-250={baseline_res.t_0_250_s:.2f}s, 1/4mi={baseline_res.t_quarter_mile_s:.2f}s @ {baseline_res.trap_quarter_mile_kmh:.1f} km/h, "
        f"top={baseline_res.v_top_kmh:.1f} km/h"
    )
    print(
        f"Best 60-160 ({best_60_160.final_drive:.2f}): 60-160={best_60_160.t_60_160_s:.2f}s, "
        f"0-100={best_60_160.t_0_100_s:.2f}s, 100-200={best_60_160.t_100_200_s:.2f}s, "
        f"0-250={best_60_160.t_0_250_s:.2f}s"
    )
    print(
        f"Best 0-250 ({best_250.final_drive:.2f}): 0-100={best_250.t_0_100_s:.2f}s, "
        f"100-200={best_250.t_100_200_s:.2f}s, 0-250={best_250.t_0_250_s:.2f}s, "
        f"1/4mi={best_250.t_quarter_mile_s:.2f}s @ {best_250.trap_quarter_mile_kmh:.1f} km/h, "
        f"top={best_250.v_top_kmh:.1f} km/h"
    )
    print(
        f"Best 1/4mi ({best_qm.final_drive:.2f}): 1/4mi={best_qm.t_quarter_mile_s:.2f}s @ "
        f"{best_qm.trap_quarter_mile_kmh:.1f} km/h, 0-250={best_qm.t_0_250_s:.2f}s"
    )
    print(f"Charts saved to:   {out_dir}")


if __name__ == "__main__":
    main()
