"""Live interactive web app server for the Powerbands turbo & drivetrain simulator."""

from __future__ import annotations

from dataclasses import replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
from typing import Any
import numpy as np

from powerbands.compressor import LB_MIN_TO_KG_S, precision_60mm_pt6062_gen2
from powerbands.drivetrain import default_6mt_rwd
from powerbands.engine import (
    GAMMA_AIR,
    R_AIR,
    AmbientSpec,
    ChargePathSpec,
    EngineSpec,
    FuelSpec,
    default_3l_i6_ve,
)
from powerbands.solver import derive_boost_target, simulate_acceleration

STATIC_DIR = Path(__file__).resolve().parent / "static"
COMP_MAP = precision_60mm_pt6062_gen2()
BASE_VE = default_3l_i6_ve()
BASE_DT, BASE_VEH = default_6mt_rwd()


def _nan_to_none(arr: np.ndarray) -> list[Any]:
    return [None if np.isnan(x) else round(float(x), 4) for x in arr]


def compute_simulation(params: dict[str, Any]) -> dict[str, Any]:
    """Run the full physics chain and return JSON-serializable chart & KPI data."""
    disp_l = float(params.get("displacement_l", 3.0))
    redline_rpm = float(params.get("redline_rpm", 7250.0))
    max_pr_knock = float(params.get("max_pr_knock", 2.65))
    min_sm = float(params.get("min_surge_margin", 0.12))
    spool_mid_rpm = float(params.get("spool_mid_rpm", 3000.0))
    mode = str(params.get("mode", "max_boost"))
    ic_eff = float(params.get("ic_effectiveness", 0.78))
    dp_cold_kpa = float(params.get("dp_cold_kpa", 7.0))
    t_amb_c = float(params.get("t_amb_c", 20.0))
    lambda_wot = float(params.get("lambda_wot", 0.84))
    bsfc = float(params.get("bsfc", 0.325))
    final_drive = float(params.get("final_drive", BASE_DT.final_drive))
    dt_eff = float(params.get("drivetrain_eff", BASE_DT.efficiency))
    tire_mu = float(params.get("tire_mu", BASE_VEH.tire_mu))
    mass_kg = float(params.get("mass_kg", BASE_VEH.mass_kg))

    ambient = AmbientSpec(p_amb_kpa=101.325, t_amb=t_amb_c + 273.15, dp_inlet_kpa=3.0)
    charge = ChargePathSpec(ic_effectiveness=ic_eff, dp_cold_kpa=dp_cold_kpa)
    fuel = FuelSpec(lambda_wot=lambda_wot, bsfc_kg_per_kwh=bsfc)
    engine = EngineSpec(
        name=f"{disp_l:.1f}L I6",
        displacement_m3=disp_l / 1000.0,
        redline_rpm=redline_rpm,
        ve_model=BASE_VE,
        fuel=fuel,
        charge=charge,
    )
    dt = replace(BASE_DT, final_drive=final_drive, efficiency=dt_eff)
    veh = replace(BASE_VEH, tire_mu=tire_mu, mass_kg=mass_kg)

    rpm_grid = np.arange(1500.0, redline_rpm + 1.0, 250.0)
    if rpm_grid[-1] < redline_rpm:
        rpm_grid = np.append(rpm_grid, redline_rpm)

    locus = derive_boost_target(
        rpm_grid=rpm_grid,
        engine=engine,
        comp=COMP_MAP,
        ambient=ambient,
        min_surge_margin=min_sm,
        max_pr_knock=max_pr_knock,
        apply_spool_envelope=True,
        spool_mid_rpm=spool_mid_rpm,
        mode=mode,
    )

    # 1. Compressor map boundaries & efficiency grid
    pr_line = np.linspace(float(COMP_MAP.pr_grid[0]), float(COMP_MAP.pr_grid[-1]), 45)
    surge_mc = COMP_MAP.surge_flow(pr_line)
    sm_mc = surge_mc / max(1.0 - min_sm, 0.05)
    choke_mc = COMP_MAP.choke_flow(pr_line)

    mc_grid = np.linspace(0.02, float(np.max(COMP_MAP.choke_mc)) * 1.05, 55)
    pr_grid = np.linspace(float(COMP_MAP.pr_grid[0]), float(COMP_MAP.pr_grid[-1]), 45)
    mc_mesh, pr_mesh = np.meshgrid(mc_grid, pr_grid)
    eta_map = COMP_MAP.efficiency(mc_mesh, pr_mesh)

    # 2. Compressor map projected onto VE axes (RPM x MAP [kPa]) - vectorized
    ve_rpm_vals = np.linspace(1500.0, max(7500.0, redline_rpm), 30)
    ve_map_vals = np.linspace(100.0, 300.0, 26)
    rpm_grid2d, map_grid2d = np.meshgrid(ve_rpm_vals, ve_map_vals)
    pr_grid2d = (map_grid2d + dp_cold_kpa) / ambient.p1c_kpa
    exp = (GAMMA_AIR - 1.0) / GAMMA_AIR
    eta_v_2d = engine.ve_model.ve(rpm_grid2d, map_grid2d)

    eta_2d = np.full_like(pr_grid2d, 0.72)
    for _ in range(6):
        t2_2d = ambient.t1 * (1.0 + (pr_grid2d**exp - 1.0) / np.maximum(eta_2d, 0.2))
        t_man_2d = t2_2d - ic_eff * (t2_2d - ambient.t_amb)
        rho_2d = (map_grid2d * 1000.0) / (R_AIR * t_man_2d)
        m_air_2d = eta_v_2d * rho_2d * engine.displacement_m3 * (rpm_grid2d / 120.0)
        m_c_2d = COMP_MAP.to_corrected_flow(m_air_2d, ambient.t1, ambient.p1c_kpa)
        eta_new_2d = COMP_MAP.efficiency(m_c_2d, pr_grid2d)
        eta_2d = np.where(np.isnan(eta_new_2d), eta_2d, 0.5 * eta_2d + 0.5 * eta_new_2d)

    t2_2d = ambient.t1 * (1.0 + (pr_grid2d**exp - 1.0) / np.maximum(eta_2d, 0.2))
    t_man_2d = t2_2d - ic_eff * (t2_2d - ambient.t_amb)
    rho_2d = (map_grid2d * 1000.0) / (R_AIR * t_man_2d)
    m_air_2d = eta_v_2d * rho_2d * engine.displacement_m3 * (rpm_grid2d / 120.0)
    m_c_2d = COMP_MAP.to_corrected_flow(m_air_2d, ambient.t1, ambient.p1c_kpa)
    ve_eta_2d = COMP_MAP.efficiency(m_c_2d, pr_grid2d)
    sm_2d = COMP_MAP.surge_margin_flow(m_c_2d, pr_grid2d)

    ve_eta_grid = [_nan_to_none(row) for row in ve_eta_2d]
    surge_map_kpa = []
    sm_map_kpa = []
    for col in range(len(ve_rpm_vals)):
        s_idx = np.flatnonzero(sm_2d[:, col] <= 0.0)
        sm_idx = np.flatnonzero(sm_2d[:, col] <= min_sm)
        surge_map_kpa.append(float(ve_map_vals[s_idx[0]]) if len(s_idx) > 0 else None)
        sm_map_kpa.append(float(ve_map_vals[sm_idx[0]]) if len(sm_idx) > 0 else None)

    # 3. Per-gear curves
    rpms_arr = np.array([p.rpm for p in locus])
    p_wheel_kw_arr = np.array([p.brake_power_w * dt.efficiency / 1000.0 for p in locus])
    t_brake_nm_arr = np.array([p.brake_torque_nm for p in locus])
    shift_rpm = float(rpms_arr[-1])

    per_gear = []
    v_max_all = 100.0
    for g_idx, ratio in enumerate(dt.gear_ratios):
        rpm_in = dt.shift_entry_rpm(shift_rpm, g_idx, idle_rpm=float(rpms_arr[0]))
        mask = (rpms_arr >= rpm_in - 150.0) & (rpms_arr <= shift_rpm)
        if not np.any(mask):
            continue
        g_rpms = rpms_arr[mask]
        v_kmh = dt.road_speed_mps(g_rpms, g_idx) * 3.6
        v_max_all = max(v_max_all, float(np.max(v_kmh)))
        per_gear.append(
            {
                "gear": g_idx + 1,
                "ratio": ratio,
                "speed_kmh": [round(float(v), 2) for v in v_kmh],
                "wheel_kw": [round(float(w), 2) for w in p_wheel_kw_arr[mask]],
                "wheel_force_kn": [round(float(f) / 1000.0, 3) for f in dt.wheel_force_n(t_brake_nm_arr[mask], g_idx)],
            }
        )

    v_road_mps = np.linspace(0.0, max(v_max_all / 3.6, 80.0), 50)
    road_load_kn = veh.road_load_n(v_road_mps) / 1000.0
    traction_kn = veh.max_traction_force_n / 1000.0

    # 4. KPIs & acceleration
    peak_b = max(locus, key=lambda x: x.brake_power_w)
    peak_t = max(locus, key=lambda x: x.brake_torque_nm)
    accel = simulate_acceleration(locus, dt, veh, shift_time_s=0.25)

    def _safe(val: float) -> float | None:
        return None if np.isnan(val) else round(float(val), 2)

    return {
        "locus": [
            {
                "rpm": round(float(p.rpm), 1),
                "pr": round(float(p.pr), 3),
                "boost_kpa": round(float(p.boost_kpa), 1),
                "p_man_kpa": round(float(p.p_man_kpa), 1),
                "m_c": round(float(p.m_c), 4),
                "m_c_lb_min": round(float(p.m_c / LB_MIN_TO_KG_S), 1),
                "eta_c": None if np.isnan(p.eta_c) else round(float(p.eta_c), 4),
                "surge_margin": round(float(p.surge_margin), 4),
                "t_man_c": round(float(p.t_man_k - 273.15), 1),
                "brake_kw": round(float(p.brake_power_w / 1000.0), 1),
                "wheel_kw": round(float(p.brake_power_w * dt.efficiency / 1000.0), 1),
                "torque_nm": round(float(p.brake_torque_nm), 1),
                "in_bounds": bool(p.in_bounds),
                "limiter": p.limiting_factor,
            }
            for p in locus
        ],
        "compressor_map": {
            "name": COMP_MAP.name,
            "pr_line": [round(float(x), 3) for x in pr_line],
            "surge_mc": [round(float(x), 4) for x in surge_mc],
            "sm_mc": [round(float(x), 4) for x in sm_mc],
            "choke_mc": [round(float(x), 4) for x in choke_mc],
            "mc_grid": [round(float(x), 4) for x in mc_grid],
            "pr_grid": [round(float(x), 3) for x in pr_grid],
            "eta_grid": [_nan_to_none(row) for row in eta_map],
        },
        "ve_axes_map": {
            "rpm_vals": [round(float(x), 1) for x in ve_rpm_vals],
            "map_vals": [round(float(x), 1) for x in ve_map_vals],
            "eta_grid": ve_eta_grid,
            "surge_map_kpa": surge_map_kpa,
            "sm_map_kpa": sm_map_kpa,
        },
        "per_gear": per_gear,
        "road_load": {
            "speed_kmh": [round(float(v * 3.6), 1) for v in v_road_mps],
            "force_kn": [round(float(f), 3) for f in road_load_kn],
            "traction_kn": round(float(traction_kn), 2),
        },
        "metrics": {
            "peak_brake_kw": round(float(peak_b.brake_power_w / 1000.0), 1),
            "peak_brake_hp": round(float(peak_b.brake_power_w / 745.7), 0),
            "peak_brake_rpm": int(round(peak_b.rpm)),
            "peak_wheel_kw": round(float(peak_b.brake_power_w * dt.efficiency / 1000.0), 1),
            "peak_wheel_hp": round(float(peak_b.brake_power_w * dt.efficiency / 745.7), 0),
            "peak_torque_nm": round(float(peak_t.brake_torque_nm), 0),
            "peak_torque_rpm": int(round(peak_t.rpm)),
            "t_0_100_s": _safe(accel.t_0_100_s),
            "t_60_160_s": _safe(accel.t_60_160_s),
            "t_100_200_s": _safe(accel.t_100_200_s),
            "t_0_250_s": _safe(accel.t_0_250_s),
            "t_quarter_mile_s": _safe(accel.t_quarter_mile_s),
            "trap_quarter_mile_kmh": _safe(accel.trap_quarter_mile_kmh),
            "v_top_kmh": _safe(accel.v_top_kmh),
        },
    }


class PowerbandsHandler(BaseHTTPRequestHandler):
    """HTTP handler serving the static dashboard and JSON simulation API."""

    def do_GET(self) -> None:
        if self.path == "/" or self.path.startswith("/index.html"):
            html = (STATIC_DIR / "index.html").read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(html)))
            self.end_headers()
            self.wfile.write(html)
            return
        self.send_error(404)

    def do_POST(self) -> None:
        if self.path == "/api/solve":
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length) if length > 0 else b"{}"
            params = json.loads(raw.decode("utf-8"))
            result = compute_simulation(params)
            body = json.dumps(result).encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        self.send_error(404)

    def log_message(self, format: str, *args: Any) -> None:
        pass  # Keep terminal output quiet


def main() -> None:
    host = "127.0.0.1"
    port = 8050
    server = ThreadingHTTPServer((host, port), PowerbandsHandler)
    print(f"Powerbands live app running at http://{host}:{port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        server.server_close()


if __name__ == "__main__":
    main()
