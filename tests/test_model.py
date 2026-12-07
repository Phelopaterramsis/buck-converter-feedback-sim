"""Checks against the values reported in the project report (run: pytest)."""
import numpy as np
import pytest

from buck_sim import (Controller, Converter, Event, REPORT_DESIGN, components_from_pid,
                      design_pid, freq_axis, margins, simulate_switching, step_metrics)

PI = np.pi
CONV = Converter()
F = freq_axis(10, 0.49 * CONV.fs, 200000)
S = 2j * PI * F


def test_steady_state():
    ss = CONV.steady_state()
    assert ss["D"] == pytest.approx(1 / 3)
    assert ss["I"] == pytest.approx(4.0)
    assert ss["diL"] == pytest.approx(0.2857, abs=1e-3)
    assert ss["ccm"]


def test_plant_parameters():
    p = CONV.params()
    assert p["f0"] == pytest.approx(2313.8, abs=1)
    assert p["Q"] == pytest.approx(2.007, abs=0.005)
    assert p["fz"] == pytest.approx(169.3e3, rel=1e-3)


def test_uncompensated_loop():
    m = margins(F, CONV.Tu(S))
    assert m["fc"] == pytest.approx(9.22e3, rel=0.01)
    assert m["pm"] == pytest.approx(10.7, abs=0.2)


@pytest.mark.parametrize("Vg, fc, pm", [(36, 34.28e3, 55.8), (48, 44.0e3, 56.0), (60, 53.27e3, 54.9)])
def test_report_design(Vg, fc, pm):
    m = margins(F, CONV.Tu(S, Vg=Vg) * REPORT_DESIGN.Gc(S))
    assert m["fc"] == pytest.approx(fc, rel=0.01)
    assert m["pm"] == pytest.approx(pm, abs=0.3)


def test_auto_design_hits_target():
    d = design_pid(CONV, 35e3, 55)
    assert d["theta"] == pytest.approx(61.17, abs=0.05)
    comp = components_from_pid(d)
    m = margins(F, CONV.Tu(S) * comp.Gc(S))
    assert m["fc"] == pytest.approx(35e3, rel=0.005)
    assert m["pm"] == pytest.approx(55, abs=0.2)


def test_load_step_switching_model():
    r = simulate_switching(CONV, Controller("type3", REPORT_DESIGN), 2.2e-3, [Event(1e-3, "R", 4.0)])
    met = step_metrics(r, 1e-3, 12.0, CONV.Ts)
    assert met["v_max"] == pytest.approx(12.089, abs=0.003)
    assert met["final_mean"] == pytest.approx(12.0, abs=0.002)


def test_open_loop_line_step():
    r = simulate_switching(CONV, Controller("open", D_open=0.25), 4e-3, [Event(0.5e-3, "Vg", 60.0)], Vg0=48.0)
    assert r["v"][r["t"] > 3.5e-3].mean() == pytest.approx(15.0, abs=0.05)


def test_proportional_only_has_steady_state_error():
    r = simulate_switching(CONV, Controller("prop", K=1.0), 2e-3)
    assert r["v"][r["t"] > 1.5e-3].mean() == pytest.approx(5 * 36 / (1 + 15), abs=0.03)


def test_conditional_stability_flag():
    """Auto-design pushed to 60 kHz: the phase dips below -180 deg where |T| > 1 (conditionally
    stable). That crossing must not be reported as a (negative) gain margin."""
    comp = components_from_pid(design_pid(CONV, 60e3, 55)).rounded()
    m = margins(F, CONV.Tu(S) * comp.Gc(S))
    assert m["conditional"]
    assert m["mag180_cond_db"] > 20
    assert not np.isfinite(m["gm_db"]) or m["gm_db"] > 0
    m0 = margins(F, CONV.Tu(S) * REPORT_DESIGN.Gc(S))
    assert not m0["conditional"]
