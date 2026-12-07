"""buck_sim: small-signal design and time-domain simulation of a voltage-mode buck converter."""
from .model import Converter, margins, freq_axis
from .compensator import TypeIII, REPORT_DESIGN, design_pid, components_from_pid, Gc_pid
from .simulate import (Controller, Event, simulate_switching, simulate_averaged,
                       measure_loop_gain, step_metrics)

__all__ = ["Converter", "margins", "freq_axis", "TypeIII", "REPORT_DESIGN", "design_pid",
           "components_from_pid", "Gc_pid", "Controller", "Event", "simulate_switching",
           "simulate_averaged", "measure_loop_gain", "step_metrics"]
