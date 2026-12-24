"""Matplotlib chart generation for compressor map, dyno curve, and per-gear powerband."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from powerbands.compressor import LB_MIN_TO_KG_S, CompressorMap
from powerbands.drivetrain import DrivetrainSpec, VehicleSpec
from powerbands.engine import AmbientSpec, EngineSpec, VEModel
from powerbands.solver import AccelResult, OperatingPoint, solve_operating_point


def plot_annotated_compressor_map(
    comp: CompressorMap,
    engine: EngineSpec,
    ambient: AmbientSpec,
    locus: list[OperatingPoint],
    out_path: Path,
    min_surge_margin: float = 0.12,
    dt: DrivetrainSpec | None = None,
) -> None:
    """Plot the compressor map with efficiency islands, constant-RPM lines, and target locus."""
    fig, ax = plt.subplots(figsize=(10, 7))

    mc_grid = np.linspace(0.01, float(np.max(comp.choke_mc)) * 1.05, 180)
    pr_grid = np.linspace(float(comp.pr_grid[0]), float(comp.pr_grid[-1]), 160)
    mc_mesh, pr_mesh = np.meshgrid(mc_grid, pr_grid)
    eta_mesh = comp.efficiency(mc_mesh, pr_mesh)

    levels = [0.58, 0.62, 0.66, 0.70, 0.73, 0.75, 0.765]
    cf = ax.contourf(mc_mesh, pr_mesh, eta_mesh, levels=levels, cmap="YlGnBu", extend="max", alpha=0.85)
    cs = ax.contour(mc_mesh, pr_mesh, eta_mesh, levels=levels, colors="#1f3b4d", linewidths=0.7)
    ax.clabel(cs, fmt=lambda v: f"{v*100:.0f}%", fontsize=8)
    cbar = fig.colorbar(cf, ax=ax, label="Compressor efficiency $\\eta_c$")

    # Surge, surge margin, and choke lines
    pr_line = np.linspace(float(comp.pr_grid[0]), float(comp.pr_grid[-1]), 100)
    surge_line = comp.surge_flow(pr_line)
    sm_line = surge_line / (1.0 - min_surge_margin)
    choke_line = comp.choke_flow(pr_line)

    ax.plot(surge_line, pr_line, "r-", lw=2.2, label="Surge line")
    ax.plot(sm_line, pr_line, "r--", lw=1.4, label=f"{min_surge_margin*100:.0f}% surge margin")
    ax.plot(choke_line, pr_line, "k:", lw=1.8, label="Choke line (58%)")

    # Constant-RPM engine demand lines (sweeping PR)
    rpm_lines = [2500, 3500, 4500, 5500, 6500, 7200]
    pr_sweep = np.linspace(1.05, float(comp.pr_grid[-1]), 45)
    for rpm in rpm_lines:
        mcs, prs = [], []
        for pr in pr_sweep:
            pt = solve_operating_point(float(rpm), float(pr), engine, comp, ambient)
            if pt.in_bounds:
                mcs.append(pt.m_c)
                prs.append(pt.pr)
        if mcs:
            ax.plot(mcs, prs, color="#666666", lw=0.9, alpha=0.75)
            ax.text(mcs[-1], prs[-1] + 0.04, f"{rpm}", fontsize=7.5, color="#444444", ha="center")

    # Derived WOT operating locus
    valid_pts = [p for p in locus if p.in_bounds]
    if valid_pts:
        loc_mc = [p.m_c for p in valid_pts]
        loc_pr = [p.pr for p in valid_pts]
        ax.plot(loc_mc, loc_pr, "o-", color="#d62728", lw=2.8, ms=5, zorder=5, label="WOT run locus (2000–7250 rpm)")

        # Direction arrows along the WOT pull
        for idx in [3, 8, 14]:
            if idx + 1 < len(valid_pts):
                ax.annotate(
                    "",
                    xy=(loc_mc[idx + 1], loc_pr[idx + 1]),
                    xytext=(loc_mc[idx], loc_pr[idx]),
                    arrowprops=dict(arrowstyle="->", color="#8c1515", lw=2.0),
                    zorder=6,
                )

        # Clean non-overlapping RPM labels
        label_rpms = {2000, 2500, 3000, 3500, 4000, 4500, 5000, 6000, 7250}
        for p in valid_pts:
            if int(round(p.rpm)) in label_rpms:
                dy = -12 if p.rpm < 4500 else (10 if int(round(p.rpm)) in {5000, 7250} else -13)
                dx = 6 if p.rpm < 5000 else -4
                ax.annotate(
                    f"{int(p.rpm)}",
                    (p.m_c, p.pr),
                    textcoords="offset points",
                    xytext=(dx, dy),
                    fontsize=7.5,
                    fontweight="bold",
                    color="#8c1515",
                    zorder=7,
                )

        # Annotate V160 gear entry RPMs along the WOT locus
        if dt is not None:
            shift_rpm = float(valid_pts[-1].rpm)
            rpms_arr = np.array([p.rpm for p in valid_pts])
            mc_arr = np.array(loc_mc)
            pr_arr = np.array(loc_pr)
            gear_lines = []
            for g_idx in range(len(dt.gear_ratios)):
                n_in = dt.shift_entry_rpm(shift_rpm, g_idx, idle_rpm=float(rpms_arr[0]))
                gear_lines.append(f"G{g_idx + 1}: {int(round(n_in))}–{int(round(shift_rpm))} rpm")
                if g_idx in (1, 2, 3):  # mark G2, G3, G4 entry ticks on the locus
                    mc_in = float(np.interp(n_in, rpms_arr, mc_arr))
                    pr_in = float(np.interp(n_in, rpms_arr, pr_arr))
                    ax.plot(mc_in, pr_in, "|", color="black", ms=12, mew=2.0, zorder=8)
            ax.text(
                0.98,
                0.03,
                "V160 WOT gear windows:\n" + "\n".join(gear_lines),
                transform=ax.transAxes,
                fontsize=7.5,
                va="bottom",
                ha="right",
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.9),
                zorder=9,
            )

    ax.set_xlabel("Corrected mass flow $\\dot{m}_c$ [kg/s]")
    ax.set_ylabel("Pressure ratio $PR$")
    ax.set_title(f"{comp.name}\nwith {engine.name} constant-RPM lines & derived boost locus")
    ax.set_xlim(0.0, float(np.max(comp.choke_mc)) * 1.12)
    ax.set_ylim(1.0, float(comp.pr_grid[-1]) + 0.15)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", fontsize=8.5)

    # Secondary top axis in lb/min
    secax = ax.secondary_xaxis(
        "top",
        functions=(lambda x: x / LB_MIN_TO_KG_S, lambda x: x * LB_MIN_TO_KG_S),
    )
    secax.set_xlabel("Corrected mass flow [lb/min]")

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_dyno_and_boost(
    locus: list[OperatingPoint],
    dt: DrivetrainSpec,
    engine: EngineSpec,
    out_path: Path,
    eff_locus: list[OperatingPoint] | None = None,
) -> None:
    """Plot derived boost target, brake/wheel power, and brake torque vs. RPM."""
    rpms = np.array([p.rpm for p in locus])
    boost_kpa = np.array([p.boost_kpa for p in locus])
    p_brake_kw = np.array([p.brake_power_w / 1000.0 for p in locus])
    p_wheel_kw = p_brake_kw * dt.efficiency
    t_brake_nm = np.array([p.brake_torque_nm for p in locus])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw={"height_ratios": [1, 1.5]})

    # Top panel: Boost target (kPa gauge & PR)
    ax1.plot(rpms, boost_kpa, "o-", color="#1f77b4", lw=2.2, label="Max-boost locus [kPa]")
    if eff_locus is not None:
        ax1.plot(
            [p.rpm for p in eff_locus],
            [p.boost_kpa for p in eff_locus],
            "s--",
            color="#ff7f0e",
            lw=2.0,
            ms=4,
            label="Efficiency-guided locus [kPa]",
        )
    ax1.set_ylabel("Gauge boost [kPa]", color="#1f77b4")
    ax1.tick_params(axis="y", labelcolor="#1f77b4")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper left", fontsize=8.5)
    ax1_r = ax1.twinx()
    ax1_r.plot(rpms, [p.eta_c * 100.0 for p in locus], ":", color="#7f7f7f", lw=1.4, label="Max-boost $\\eta_c$ [%]")
    if eff_locus is not None:
        ax1_r.plot(
            [p.rpm for p in eff_locus],
            [p.eta_c * 100.0 for p in eff_locus],
            ":",
            color="#9467bd",
            lw=1.8,
            label="Eff-guided $\\eta_c$ [%]",
        )
    ax1_r.set_ylabel("Compressor efficiency $\\eta_c$ [%]", color="#555555")
    ax1_r.legend(loc="lower right", fontsize=8)
    ax1.set_title(f"{engine.name} — Max-Boost vs. Efficiency-Guided Target & Dyno")

    # Bottom panel: Power (kW) & Torque (N*m)
    l1 = ax2.plot(rpms, p_brake_kw, "-", color="#d62728", lw=2.3, label="Brake power (max-boost) [kW]")
    l2 = ax2.plot(rpms, p_wheel_kw, "--", color="#e377c2", lw=1.8, label=f"Wheel power (max-boost) [kW]")
    extra_lines = []
    if eff_locus is not None:
        extra_lines = ax2.plot(
            [p.rpm for p in eff_locus],
            [p.brake_power_w / 1000.0 for p in eff_locus],
            "-.",
            color="#ff7f0e",
            lw=2.0,
            label="Brake power (eff-guided) [kW]",
        )
    ax2.set_ylabel("Power [kW]", color="#d62728")
    ax2.set_xlabel("Engine speed [rpm]")
    ax2.grid(True, alpha=0.3)

    ax2_r = ax2.twinx()
    l3 = ax2_r.plot(rpms, t_brake_nm, "-", color="#2ca02c", lw=2.2, label="Brake torque (max-boost) [N·m]")
    if eff_locus is not None:
        l3 += ax2_r.plot(
            [p.rpm for p in eff_locus],
            [p.brake_torque_nm for p in eff_locus],
            ":",
            color="#17becf",
            lw=2.0,
            label="Brake torque (eff-guided) [N·m]",
        )
    ax2_r.set_ylabel("Torque [N·m]", color="#2ca02c")

    lines = l1 + l2 + extra_lines + l3
    labels = [ln.get_label() for ln in lines]
    ax2.legend(lines, labels, loc="upper left", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_per_gear_powerband(
    locus: list[OperatingPoint],
    dt: DrivetrainSpec,
    veh: VehicleSpec,
    engine: EngineSpec,
    out_path: Path,
) -> None:
    """Plot per-gear wheel power and wheel force vs. road speed (km/h)."""
    rpms = np.array([p.rpm for p in locus])
    p_wheel_kw = np.array([p.brake_power_w * dt.efficiency / 1000.0 for p in locus])
    t_brake_nm = np.array([p.brake_torque_nm for p in locus])

    shift_rpm = float(rpms[-1])
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    colors = plt.cm.tab10(np.linspace(0, 0.7, len(dt.gear_ratios)))

    v_max_all = 0.0
    for g_idx in range(len(dt.gear_ratios)):
        rpm_in = dt.shift_entry_rpm(shift_rpm, g_idx, idle_rpm=float(rpms[0]))
        mask = (rpms >= rpm_in - 150.0) & (rpms <= shift_rpm)
        if not np.any(mask):
            continue
        g_rpms = rpms[mask]
        v_kmh = dt.road_speed_mps(g_rpms, g_idx) * 3.6
        v_max_all = max(v_max_all, float(np.max(v_kmh)))

        g_p_kw = p_wheel_kw[mask]
        g_f_n = dt.wheel_force_n(t_brake_nm[mask], g_idx)

        ax1.plot(v_kmh, g_p_kw, lw=2.2, color=colors[g_idx], label=f"Gear {g_idx + 1} ({dt.gear_ratios[g_idx]:.2f})")
        ax2.plot(v_kmh, g_f_n / 1000.0, lw=2.2, color=colors[g_idx], label=f"Gear {g_idx + 1}")

    # Road load and traction limit on wheel force plot
    v_grid_mps = np.linspace(0.0, max(v_max_all / 3.6, 80.0), 120)
    f_road_kn = veh.road_load_n(v_grid_mps) / 1000.0
    f_trac_kn = veh.max_traction_force_n / 1000.0

    ax2.plot(v_grid_mps * 3.6, f_road_kn, "k--", lw=1.6, label="Road load (drag + rolling)")
    ax2.axhline(f_trac_kn, color="red", ls=":", lw=1.8, label=f"Traction limit (~{f_trac_kn:.1f} kN)")

    ax1.set_ylabel("Wheel power [kW]")
    ax1.set_title(f"{engine.name} — Per-Gear Powerband vs. Road Speed")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="lower right", ncol=2, fontsize=8.5)

    ax2.set_ylabel("Wheel force [kN]")
    ax2.set_xlabel("Road speed [km/h]")
    ax2.set_ylim(0, max(f_trac_kn * 2.2, 16.0))
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", ncol=2, fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_ve_surface(ve_model: VEModel, engine_name: str, out_path: Path) -> None:
    """Plot the 2-D VE surface (RPM x MAP [kPa]) as an annotated heatmap and 3-D surface."""
    fig = plt.figure(figsize=(16, 7))

    # Left: 2-D heatmap with exact grid values
    ax1 = fig.add_subplot(1, 2, 1)
    # ve_table shape is (n_rpm, n_map); transpose so y=MAP [kPa], x=RPM
    ve_pct = ve_model.ve_table.T * 100.0
    im = ax1.imshow(
        ve_pct,
        origin="lower",
        aspect="auto",
        cmap="viridis",
        vmin=float(np.min(ve_pct)) - 1.0,
        vmax=float(np.max(ve_pct)) + 0.5,
    )
    ax1.set_xticks(np.arange(len(ve_model.rpm_grid)))
    ax1.set_xticklabels([f"{int(r)}" for r in ve_model.rpm_grid], rotation=55, fontsize=7)
    ax1.set_yticks(np.arange(len(ve_model.map_kpa_grid)))
    ax1.set_yticklabels([f"{int(p)}" for p in ve_model.map_kpa_grid], fontsize=8)
    ax1.set_xlabel("Engine speed [rpm]")
    ax1.set_ylabel("Manifold absolute pressure [kPa]")
    ax1.set_title(f"{engine_name} — 2-D VE Table [%]")

    mid_val = 0.5 * (float(np.min(ve_pct)) + float(np.max(ve_pct)))
    for i in range(len(ve_model.map_kpa_grid)):
        for j in range(len(ve_model.rpm_grid)):
            val = ve_pct[i, j]
            color = "black" if val > mid_val else "white"
            ax1.text(j, i, f"{val:.1f}", ha="center", va="center", color=color, fontsize=6.0)

    fig.colorbar(im, ax=ax1, label="Volumetric efficiency [%]")

    # Right: 3-D surface
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    rpm_mesh, map_mesh = np.meshgrid(ve_model.rpm_grid, ve_model.map_kpa_grid)
    surf = ax2.plot_surface(rpm_mesh, map_mesh, ve_pct, cmap="viridis", edgecolor="k", linewidth=0.35, alpha=0.9)
    ax2.set_xlabel("RPM", labelpad=8)
    ax2.set_ylabel("MAP [kPa]", labelpad=8)
    ax2.set_zlabel("VE [%]")
    ax2.set_title(f"{engine_name} — 3-D VE Surface")
    ax2.view_init(elev=26, azim=-130)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_compressor_map_on_ve_axes(
    comp: CompressorMap,
    engine: EngineSpec,
    ambient: AmbientSpec,
    locus: list[OperatingPoint],
    out_path: Path,
    min_surge_margin: float = 0.12,
    eff_locus: list[OperatingPoint] | None = None,
) -> None:
    """Project the compressor map (efficiency, surge, choke) onto VE axes: RPM x MAP [kPa]."""
    rpm_vals = np.linspace(float(engine.ve_model.rpm_grid[0]), float(engine.ve_model.rpm_grid[-1]), 75)
    map_min_kpa = max(100.0, float(engine.ve_model.map_kpa_grid[0]))
    map_max_kpa = float(engine.ve_model.map_kpa_grid[-1])
    map_vals = np.linspace(map_min_kpa, map_max_kpa, 65)

    eta_grid = np.full((len(map_vals), len(rpm_vals)), np.nan)
    sm_grid = np.full((len(map_vals), len(rpm_vals)), np.nan)
    choke_diff = np.full((len(map_vals), len(rpm_vals)), np.nan)

    for i, p_man_kpa in enumerate(map_vals):
        pr = (float(p_man_kpa) + engine.charge.dp_cold_kpa) / ambient.p1c_kpa
        if pr < float(comp.pr_grid[0]) or pr > float(comp.pr_grid[-1]):
            continue
        for j, rpm in enumerate(rpm_vals):
            pt = solve_operating_point(float(rpm), pr, engine, comp, ambient)
            eta_grid[i, j] = pt.eta_c
            sm_grid[i, j] = pt.surge_margin
            choke_diff[i, j] = float(comp.choke_flow(pr)) - pt.m_c

    fig, ax = plt.subplots(figsize=(10, 7))
    rpm_mesh, map_mesh = np.meshgrid(rpm_vals, map_vals)

    levels = [0.58, 0.62, 0.66, 0.70, 0.73, 0.75, 0.765]
    cf = ax.contourf(rpm_mesh, map_mesh, eta_grid, levels=levels, cmap="YlGnBu", extend="max", alpha=0.85)
    cs = ax.contour(rpm_mesh, map_mesh, eta_grid, levels=levels, colors="#1f3b4d", linewidths=0.7)
    ax.clabel(cs, fmt=lambda v: f"{v*100:.0f}%", fontsize=8)
    fig.colorbar(cf, ax=ax, pad=0.11, label="Compressor efficiency $\\eta_c$")

    # Surge line (SM = 0), surge margin line (SM = min_surge_margin), and choke line (m_c = m_choke)
    ax.contour(rpm_mesh, map_mesh, sm_grid, levels=[0.0], colors="red", linewidths=2.2)
    ax.contour(rpm_mesh, map_mesh, sm_grid, levels=[min_surge_margin], colors="red", linewidths=1.4, linestyles="--")
    ax.contour(rpm_mesh, map_mesh, choke_diff, levels=[0.0], colors="black", linewidths=1.8, linestyles=":")

    # Proxy artists for legend
    ax.plot([], [], "r-", lw=2.2, label="Surge line (SM = 0%)")
    ax.plot([], [], "r--", lw=1.4, label=f"{min_surge_margin*100:.0f}% surge margin")
    ax.plot([], [], "k:", lw=1.8, label="Choke line (58%)")

    # Derived WOT locus in (RPM, MAP [kPa])
    valid_pts = [p for p in locus if p.in_bounds]
    if valid_pts:
        ax.plot(
            [p.rpm for p in valid_pts],
            [p.p_man_kpa for p in valid_pts],
            "o-",
            color="#d62728",
            lw=2.8,
            ms=5,
            zorder=5,
            label="Max-boost WOT locus",
        )
    if eff_locus is not None:
        valid_eff = [p for p in eff_locus if p.in_bounds]
        if valid_eff:
            ax.plot(
                [p.rpm for p in valid_eff],
                [p.p_man_kpa for p in valid_eff],
                "s--",
                color="#ff7f0e",
                lw=2.2,
                ms=4.5,
                zorder=6,
                label="Efficiency-guided locus",
            )

    ax.set_xlabel("Engine speed [rpm]")
    ax.set_ylabel("Manifold absolute pressure [kPa]")
    ax.set_title(f"{comp.name} projected onto VE axes\n({engine.name}, RPM × MAP [kPa])")
    ax.set_xlim(float(rpm_vals[0]), float(rpm_vals[-1]))
    ax.set_ylim(map_min_kpa, map_max_kpa)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", fontsize=8.5)

    # Secondary right axis for gauge boost [kPa]
    secax = ax.secondary_yaxis(
        "right",
        functions=(lambda p: p - ambient.p_amb_kpa, lambda b: b + ambient.p_amb_kpa),
    )
    secax.set_ylabel("Gauge boost [kPa]")

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def plot_final_drive_optimization(
    results: list[AccelResult],
    baseline_fd: float,
    best_fd: float,
    out_path: Path,
) -> None:
    """Plot 0-100, 100-200, 0-250 km/h, and 1/4-mile times vs. final drive ratio."""
    fds = np.array([r.final_drive for r in results])
    t_0_100 = np.array([r.t_0_100_s for r in results])
    t_60_160 = np.array([r.t_60_160_s for r in results])
    t_100_200 = np.array([r.t_100_200_s for r in results])
    t_0_250 = np.array([r.t_0_250_s for r in results])
    t_qm = np.array([r.t_quarter_mile_s for r in results])
    v_top = np.array([r.v_top_kmh for r in results])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    ax1.plot(fds, t_0_100, "o-", lw=2.0, ms=4, label="0–100 km/h [s]")
    ax1.plot(fds, t_60_160, "d-", lw=2.0, ms=4, label="60–160 km/h [s]")
    ax1.plot(fds, t_100_200, "s-", lw=2.0, ms=4, label="100–200 km/h [s]")
    ax1.plot(fds, t_qm, "^-", lw=2.0, ms=4, label="1/4-mile ET [s]")
    ax1.axvline(baseline_fd, color="#666666", ls="--", lw=1.4, label=f"Stock JDM V160 ({baseline_fd:.3f})")
    ax1.axvline(best_fd, color="#d62728", ls="-.", lw=1.8, label=f"Optimal 0–250 ({best_fd:.2f})")
    ax1.set_ylabel("Elapsed time [s]")
    ax1.set_title("Getrag V160 Final Drive Optimization (Traction-Limited, 0.25 s shift)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper right", ncol=2, fontsize=8.5)

    l1 = ax2.plot(fds, t_0_250, "o-", color="#9467bd", lw=2.2, ms=4, label="0–250 km/h [s]")
    ax2.axvline(baseline_fd, color="#666666", ls="--", lw=1.4)
    ax2.axvline(best_fd, color="#d62728", ls="-.", lw=1.8)
    ax2.set_ylabel("0–250 km/h time [s]", color="#9467bd")
    ax2.set_xlabel("Final drive ratio $i_f$")
    ax2.grid(True, alpha=0.3)

    ax2_r = ax2.twinx()
    l2 = ax2_r.plot(fds, v_top, "--", color="#2ca02c", lw=1.8, label="6th-gear redline / top speed [km/h]")
    ax2_r.set_ylabel("Top speed [km/h]", color="#2ca02c")

    lines = l1 + l2
    ax2.legend(lines, [ln.get_label() for ln in lines], loc="lower left", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
