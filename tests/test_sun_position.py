"""The solar heating must be computed at the balloon's position, not at launch."""

import pytest

import EarthSHAB.config as config_earth
from EarthSHAB.simulate import BalloonSimulation

from tests.conftest import _patch_config_for_forecast
from tests.tools.make_dummy_forecasts import TIMES_DT

FLOAT_ALT = 6000.0  # above the synthetic launch altitude, so the balloon drifts


def test_solver_gets_current_balloon_position(all_dummies, monkeypatch):
    """A steady 5 m/s east wind: each step must be solved where the balloon is."""
    _patch_config_for_forecast(monkeypatch, all_dummies["all_static"], TIMES_DT[1])
    monkeypatch.setitem(config_earth.simulation, "sim_time", 1)
    launch = dict(config_earth.simulation["start_coord"])

    sim = BalloonSimulation()
    solved_at = []

    def fake_solve(t, T_s, T_i, el, v, coord, alt_sp, v_sp):
        solved_at.append((coord["lat"], coord["lon"], coord["timestamp"], t))
        return [T_s, T_i, T_i, FLOAT_ALT, 0.0, 0.0, 0.0, 0.0]

    monkeypatch.setattr(sim.e, "solveVerticalTrajectory", fake_solve)
    sim.run_simulation()

    assert solved_at[0][:2] == (launch["lat"], launch["lon"])
    assert sim.lon[-1] > launch["lon"] + 0.1  # it really did drift east
    assert [p[0] for p in solved_at] == pytest.approx(sim.lat[:-1])
    assert [p[1] for p in solved_at] == pytest.approx(sim.lon[:-1])
    assert all(stamp == t for _, _, stamp, t in solved_at)  # position matches time
    assert config_earth.simulation["start_coord"] == launch
