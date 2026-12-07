"""Smoke tests of the Streamlit app: it must start with the project values and every
compensator mode / the open-loop mode must run without an exception."""
import os

import pytest
from streamlit.testing.v1 import AppTest

APP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "app.py")


def _start():
    at = AppTest.from_file(APP, default_timeout=180)
    at.run()
    assert not at.exception, [e.message for e in at.exception]
    return at


def _widget(coll, label):
    return next(w for w in coll if w.label.startswith(label))


def test_default_view_shows_report_numbers():
    at = _start()
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Duty cycle D = V/Vg"] == "0.333"
    assert metrics["Crossover fc"].startswith("34.5")      # Step 5, 40 MHz op amp
    assert metrics["Phase margin"].startswith("55.3")
    assert metrics["Conduction mode"] == "CCM"


@pytest.mark.parametrize("mode", ["Auto-design PID", "Custom R/C values", "Gc = K (proportional only)"])
def test_compensator_modes_run(mode):
    at = _start()
    _widget(at.radio, "Compensator").set_value(mode).run()
    assert not at.exception, [e.message for e in at.exception]


def test_feedback_off_runs():
    at = _start()
    _widget(at.toggle, "Feedback loop ON").set_value(False).run()
    assert not at.exception, [e.message for e in at.exception]
    assert {m.label: m.value for m in at.metric}["Crossover fc"] == "loop open"
