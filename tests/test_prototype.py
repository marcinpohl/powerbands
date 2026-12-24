"""Physics and solver verification tests for the powerbands prototype."""

from __future__ import annotations

import unittest
import numpy as np

from powerbands.compressor import precision_60mm_pt6062_gen2
from powerbands.drivetrain import default_6mt_rwd
from powerbands.engine import (
    AmbientSpec,
    ChargePathSpec,
    EngineSpec,
    FuelSpec,
    VEModel,
    compressor_outlet_state,
    compressor_shaft_power,
    default_3l_i6_ve,
)
from powerbands.solver import derive_boost_target, simulate_acceleration


class TestPhysicsChain(unittest.TestCase):
    def test_research_doc_worked_example(self) -> None:
        """Verify SI equations against Section 3 worked example in research notes."""
        ambient = AmbientSpec(p_amb_kpa=101.3, t_amb=298.0, dp_inlet_kpa=3.0)  # pressures in kPa
        charge = ChargePathSpec(ic_effectiveness=0.75, dp_cold_kpa=6.0)  # pressures in kPa
        fuel = FuelSpec(afr_stoich=14.7, lhv_j_per_kg=43.0e6, lambda_wot=0.85, bsfc_kg_per_kwh=0.33)
        ve = VEModel(
            rpm_grid=np.array([6000.0]),
            map_kpa_grid=np.array([100.0, 250.0]),  # kPa
            ve_table=np.array([[0.95, 0.95]]),
        )
        t2, t_man, p_man_kpa = compressor_outlet_state(pr=2.2, eta_c=0.72, ambient=ambient, charge=charge)

        self.assertAlmostEqual(t2, 402.6, delta=0.3)
        self.assertAlmostEqual(t_man, 324.3, delta=0.3)
        self.assertAlmostEqual(p_man_kpa, 210.3, delta=0.2)

        rho_man = (p_man_kpa * 1000.0) / (287.05 * t_man)
        m_air = 0.95 * rho_man * 0.0020 * (6000.0 / 120.0)
        self.assertAlmostEqual(m_air, 0.215, delta=0.002)

        p_comp = compressor_shaft_power(m_air, pr=2.2, eta_c=0.72, t1=ambient.t1)
        self.assertAlmostEqual(p_comp / 1000.0, 22.6, delta=0.4)

        eng = EngineSpec(name="test", displacement_m3=0.0020, redline_rpm=7000.0, ve_model=ve, fuel=fuel, charge=charge)
        _, p_brake, torque = eng.fuel_and_power(m_air, 6000.0)
        self.assertAlmostEqual(p_brake / 1000.0, 187.4, delta=1.0)
        self.assertAlmostEqual(torque, 298.0, delta=2.0)

    def test_boost_target_respects_surge_and_caps(self) -> None:
        comp = precision_60mm_pt6062_gen2()
        engine = EngineSpec(
            name="3.0L I6",
            displacement_m3=0.0030,
            redline_rpm=7200.0,
            ve_model=default_3l_i6_ve(),
        )
        ambient = AmbientSpec()
        rpm_grid = np.arange(2000.0, 7400.0, 250.0)
        min_sm = 0.12
        max_pr = 2.65

        locus = derive_boost_target(
            rpm_grid=rpm_grid,
            engine=engine,
            comp=comp,
            ambient=ambient,
            min_surge_margin=min_sm,
            max_pr_knock=max_pr,
            apply_spool_envelope=True,
        )
        self.assertEqual(len(locus), len(rpm_grid))
        for pt in locus:
            if pt.in_bounds:
                self.assertGreaterEqual(pt.surge_margin, min_sm - 1e-6)
                self.assertLessEqual(pt.pr, max_pr + 1e-6)
                self.assertLessEqual(pt.nc_rpm, comp.max_nc_rpm + 1e-6)

        eff_locus = derive_boost_target(
            rpm_grid=rpm_grid,
            engine=engine,
            comp=comp,
            ambient=ambient,
            min_surge_margin=min_sm,
            max_pr_knock=max_pr,
            apply_spool_envelope=True,
            mode="efficiency_guided",
        )
        self.assertEqual(len(eff_locus), len(rpm_grid))
        for pt in eff_locus:
            if pt.in_bounds:
                self.assertGreaterEqual(pt.surge_margin, min_sm - 1e-6)
                self.assertLessEqual(pt.pr, max_pr + 1e-6)

    def test_drivetrain_power_force_identity(self) -> None:
        dt, _ = default_6mt_rwd()
        torque = 500.0
        rpm = 6000.0
        p_wheel = dt.efficiency * torque * (2.0 * np.pi * rpm / 60.0)
        for g in range(len(dt.gear_ratios)):
            v = dt.road_speed_mps(rpm, g)
            f = dt.wheel_force_n(torque, g)
            self.assertAlmostEqual(f * v, p_wheel, places=6)

    def test_2d_ve_surface_interpolation(self) -> None:
        ve_model = default_3l_i6_ve()
        # Exact grid point: 5000 rpm, 100 kPa -> 0.97
        self.assertAlmostEqual(float(ve_model.ve(5000.0, 100.0)), 0.97, places=6)
        # Midpoint between 100 kPa and 115 kPa at 5000 rpm
        v_100 = float(ve_model.ve(5000.0, 100.0))
        v_115 = float(ve_model.ve(5000.0, 115.0))
        self.assertAlmostEqual(float(ve_model.ve(5000.0, 107.5)), 0.5 * (v_100 + v_115), places=6)
        # Clamping outside grid
        self.assertAlmostEqual(
            float(ve_model.ve(500.0, 10.0)),
            float(ve_model.ve(1000.0, 30.0)),
            places=6,
        )

    def test_acceleration_simulation_sane(self) -> None:
        comp = precision_60mm_pt6062_gen2()
        engine = EngineSpec(name="3.0L I6", displacement_m3=0.0030, redline_rpm=7200.0, ve_model=default_3l_i6_ve())
        dt, veh = default_6mt_rwd()
        locus = derive_boost_target(np.arange(1500.0, 7400.0, 250.0), engine, comp, AmbientSpec())
        res = simulate_acceleration(locus, dt, veh)
        self.assertGreater(res.t_0_100_s, 2.5)
        self.assertLess(res.t_0_100_s, 7.0)
        self.assertGreater(res.t_0_250_s, res.t_0_100_s)
        self.assertGreater(res.t_quarter_mile_s, 8.0)


if __name__ == "__main__":
    unittest.main()
