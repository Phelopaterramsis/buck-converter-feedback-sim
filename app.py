"""Interactive simulator for the Power Electronics I project:
voltage-mode PID feedback control of a 36 V -> 12 V buck converter.

Run:   streamlit run app.py
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from buck_sim import (Controller, Converter, Event, REPORT_DESIGN, TypeIII, components_from_pid,
                      design_pid, freq_axis, margins, measure_loop_gain, simulate_averaged,
                      simulate_switching, step_metrics)

PI = np.pi
BLUE, ORANGE, AQUA, GRAY, INK = "#257de0", "#f47230", "#00b894", "#8c8c8c", "#191919"
ASSETS = Path(__file__).parent / "assets"

st.set_page_config(page_title="Buck Converter Feedback Simulator", layout="wide")


# =============================================================================== helpers
def fmt_f(f):
    if not np.isfinite(f):
        return "n/a"
    return f"{f / 1e3:.2f} kHz" if f >= 1e3 else f"{f:.0f} Hz"


def eng(x, unit):
    for k, p in ((1e-12, "p"), (1e-9, "n"), (1e-6, "µ"), (1e-3, "m"), (1, ""), (1e3, "k"), (1e6, "M")):
        if abs(x) < k * 1000:
            return f"{x / k:.4g} {p}{unit}"
    return f"{x:.4g} {unit}"


def bode_figure(traces, mag_title, height=520, marks=None):
    """traces: list of (name, f, H, color, dash)."""
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.06)
    for name, f, H, color, dash in traces:
        fig.add_trace(go.Scatter(x=f, y=20 * np.log10(np.abs(H)), name=name, legendgroup=name,
                                 line=dict(color=color, width=2, dash=dash)), row=1, col=1)
        fig.add_trace(go.Scatter(x=f, y=np.degrees(np.unwrap(np.angle(H))), name=name,
                                 legendgroup=name, showlegend=False,
                                 line=dict(color=color, width=2, dash=dash)), row=2, col=1)
    for m in marks or []:
        fig.add_vline(x=m[0], line=dict(color=GRAY, width=1, dash="dot"))
        fig.add_annotation(x=np.log10(m[0]), y=1.02, yref="paper", text=m[1], showarrow=False,
                           font=dict(size=11, color=INK), xanchor="left")
    fig.update_xaxes(type="log", title_text="Frequency (Hz)", row=2, col=1)
    fig.update_xaxes(type="log", row=1, col=1)
    fig.update_yaxes(title_text=mag_title, row=1, col=1)
    fig.update_yaxes(title_text="Phase (deg)", row=2, col=1)
    fig.update_layout(height=height, template="plotly_white", margin=dict(l=60, r=20, t=40, b=40),
                      legend=dict(orientation="h", yanchor="bottom", y=1.04, x=0))
    return fig


@st.cache_data(show_spinner=False)
def run_switching(conv_t, ctl_t, events_t, t_end, Vg0, R0, Vref0):
    conv = Converter(*conv_t)
    ctl = _ctl_from_tuple(ctl_t)
    ev = [Event(*e) for e in events_t]
    return simulate_switching(conv, ctl, t_end, ev, Vg0=Vg0, R0=R0, Vref0=Vref0)


@st.cache_data(show_spinner=False)
def run_averaged(conv_t, ctl_t, events_t, t_end, Vg0, R0, Vref0):
    conv = Converter(*conv_t)
    ctl = _ctl_from_tuple(ctl_t)
    ev = [Event(*e) for e in events_t]
    return simulate_averaged(conv, ctl, t_end, ev, Vg0=Vg0, R0=R0, Vref0=Vref0)


@st.cache_data(show_spinner=False)
def run_injection(conv_t, ctl_t, freqs):
    conv = Converter(*conv_t)
    ctl = _ctl_from_tuple(ctl_t)
    out = [measure_loop_gain(conv, ctl, f) for f in freqs]
    return np.array([o[0] for o in out]), np.array([o[1] for o in out])


def _ctl_tuple(ctl: Controller):
    comp = tuple(ctl.comp.as_dict().values()) if ctl.comp else None
    return (ctl.mode, comp, ctl.K, ctl.D_open)


def _ctl_from_tuple(t):
    mode, comp, K, D = t
    return Controller(mode=mode, comp=TypeIII(*comp) if comp else None, K=K, D_open=D)


def conv_tuple(c: Converter):
    return (c.Vg, c.V, c.L, c.C, c.Ro, c.R, c.fs, c.VM, c.Vref)


# =============================================================================== sidebar
sb = st.sidebar
sb.title("Controls")
sb.caption("Change any value: every plot and simulation updates.")

with sb.expander("Power stage", expanded=True):
    Vg = st.number_input("Input voltage Vg (V)", 1.0, 200.0, 36.0, 1.0)
    V = st.number_input("Output voltage V (V)", 0.5, 100.0, 12.0, 0.5)
    L_uH = st.number_input("Inductance L (µH)", 1.0, 5000.0, 100.0, 5.0)
    C_uF = st.number_input("Capacitance C (µF)", 1.0, 10000.0, 47.0, 1.0)
    esr_on = st.toggle("Include capacitor ESR", value=True)
    Ro_m = st.number_input("ESR Ro (mΩ)", 0.0, 2000.0, 20.0, 5.0, disabled=not esr_on)
    R = st.number_input("Load R (Ω)", 0.1, 1000.0, 3.0, 0.1)
    fs_k = st.number_input("Switching frequency fs (kHz)", 10.0, 2000.0, 140.0, 10.0)
    VM = st.number_input("PWM ramp amplitude VM (V)", 0.1, 10.0, 1.0, 0.1)
    Vref = st.number_input("Reference Vref (V)", 0.5, 20.0, 5.0, 0.1)

conv = Converter(Vg=Vg, V=V, L=L_uH * 1e-6, C=C_uF * 1e-6, Ro=(Ro_m * 1e-3 if esr_on else 0.0),
                 R=R, fs=fs_k * 1e3, VM=VM, Vref=Vref)

with sb.expander("Feedback loop", expanded=True):
    fb_on = st.toggle("Feedback loop ON", value=True,
                      help="OFF = open loop: the duty cycle is fixed and nothing corrects the output.")
    comp_mode = None
    design_info = None
    if fb_on:
        comp_mode = st.radio("Compensator", ["Report design (Type III)", "Auto-design PID",
                                             "Custom R/C values", "Gc = K (proportional only)"])
    else:
        manual_D = st.toggle("Set the fixed duty cycle manually", value=False,
                             help="Default: the duty cycle that gives V just before the test step.")
        D_open = st.slider("Fixed duty cycle D", 0.0, 1.0, float(min(max(conv.V / conv.Vg, 0.0), 1.0)),
                           0.005, disabled=not manual_D)
    gbw = st.number_input("Op-amp GBW (MHz, 0 = ideal)", 0.0, 1000.0, 40.0, 5.0,
                          disabled=not fb_on)

problems = conv.validate()
st.title("Buck Converter Feedback Simulator")
REPO = "https://github.com/Phelopaterramsis/buck-converter-feedback-sim"
st.caption("EEE5317C Power Electronics I project · voltage-mode PID control · switching-model and "
           f"averaged-model simulation · Phelopater Ramsis · [source code and report on GitHub]({REPO})")
if problems:
    for p in problems:
        st.error(p)
    st.stop()

# ---- controller
comp: TypeIII | None = None
if not fb_on:
    ctl = Controller(mode="open", D_open=D_open)
elif comp_mode == "Report design (Type III)":
    comp = REPORT_DESIGN
    ctl = Controller(mode="type3", comp=comp)
elif comp_mode == "Auto-design PID":
    with sb.expander("Auto-design targets", expanded=True):
        fc_t = st.slider("Target crossover fc (kHz)", 1.0, float(round(0.45 * conv.fs / 1e3, 1)),
                         float(min(35.0, round(0.25 * conv.fs / 1e3, 1))), 0.5)
        pm_t = st.slider("Target phase margin (deg)", 20, 80, 55)
        fl_ratio = st.slider("PI zero: fL = fc / …", 3, 30, 10)
        round_std = st.toggle("Round to standard values (E96 / E24)", value=True)
    try:
        design_info = design_pid(conv, fc_t * 1e3, pm_t, fl_ratio)
        comp = components_from_pid(design_info)
        if round_std:
            comp = comp.rounded()
        ctl = Controller(mode="type3", comp=comp)
    except ValueError as e:
        st.error(f"Auto-design failed: {e}")
        st.stop()
elif comp_mode == "Custom R/C values":
    with sb.expander("Type-III components", expanded=True):
        R1 = st.number_input("R1 (kΩ)", 0.01, 10000.0, 10.0)
        R2 = st.number_input("R2 (kΩ)", 0.01, 10000.0, 40.2)
        R3 = st.number_input("R3 (Ω)", 1.0, 1e6, 698.0)
        C1 = st.number_input("C1 (nF)", 0.001, 1e5, 1.1, format="%.3f")
        C2 = st.number_input("C2 (pF)", 0.1, 1e6, 27.0)
        C3 = st.number_input("C3 (nF)", 0.001, 1e5, 1.6, format="%.3f")
    comp = TypeIII(R1 * 1e3, R2 * 1e3, R3, C1 * 1e-9, C2 * 1e-12, C3 * 1e-9)
    ctl = Controller(mode="type3", comp=comp)
else:
    with sb.expander("Proportional gain", expanded=True):
        K = st.slider("Gc = K", 0.05, 10.0, 1.0, 0.05)
    ctl = Controller(mode="prop", K=K)

gbw_hz = gbw * 1e6 if (fb_on and gbw > 0) else None


def Gc_of(s):
    if ctl.mode == "type3":
        return comp.Gc(s, gbw_hz)
    if ctl.mode == "prop":
        return ctl.K * np.ones_like(s)
    return np.zeros_like(s)


# =============================================================================== headline metrics
f = freq_axis(10, min(1e6, 0.499 * conv.fs), 3000)
s = 2j * PI * f
ss = conv.steady_state()
T = conv.Tu(s) * Gc_of(s)
mg = margins(f, T) if fb_on else None
T120 = abs(conv.Tu(2j * PI * 120) * Gc_of(np.array([2j * PI * 120]))[0]) if fb_on else 0.0

c1, c2, c3, c4, c5 = st.columns(5)
c1.metric("Duty cycle D = V/Vg", f"{ss['D']:.3f}")
if fb_on and np.isfinite(mg["fc"]):
    c2.metric("Crossover fc", fmt_f(mg["fc"]), help="Averaged small-signal model")
    pm_ok = mg["pm"] >= 30
    c3.metric("Phase margin", f"{mg['pm']:.1f}°", delta="meets ≥ 30°" if pm_ok else "below 30°",
              delta_color="normal" if pm_ok else "inverse")
else:
    c2.metric("Crossover fc", "loop open" if not fb_on else "none")
    c3.metric("Phase margin", "n/a")
c4.metric("|T| at 120 Hz", f"{20 * np.log10(T120):.1f} dB" if T120 > 0 else "loop open")
c5.metric("Conduction mode", "CCM" if ss["ccm"] else "DCM",
          help=f"K = 2L/(R Ts) = {ss['K']:.2f}, Kcrit = 1 − D = {ss['Kcrit']:.2f}")
if fb_on and np.isfinite(mg["fc"]) and mg["fc"] > conv.fs / 4:
    st.warning(f"fc = {fmt_f(mg['fc'])} is above fs/4: the averaged model becomes optimistic "
               "(ripple at the PWM input lowers the real modulator gain). Check the "
               "'Loop-gain measurement' tab.")
if fb_on and mg["conditional"]:
    st.info(f"The phase of T dips below −180° near {fmt_f(mg['f180_cond'])}, where |T| = "
            f"{mg['mag180_cond_db']:.0f} dB > 0 dB. The loop is still stable (the Nyquist plot crosses the "
            "negative real axis to the left of −1 and comes back, so there is no net encirclement), but it is "
            "conditionally stable: a large drop of the loop gain (op-amp saturation, start-up) could make it "
            "unstable. Lowering fL (PI zero) removes the dip.")
if fb_on and mg["n_crossings"] > 1:
    st.info("The loop gain crosses 0 dB more than once; the phase-margin test is not sufficient "
            "(use the Nyquist criterion).")

tabs = st.tabs(["Loop gain", "Transient simulation", "Feedback ON vs OFF", "Plant", "Compensator",
                "Circuit", "Loop-gain measurement", "About"])

# =============================================================================== tab: loop gain
with tabs[0]:
    if not fb_on:
        st.info("Feedback is OFF, so there is no loop. Showing the uncompensated loop gain "
                "Tu = H·Gvd/VM for reference.")
    colA, colB = st.columns([3, 1])
    with colB:
        show_tu = st.checkbox("Show uncompensated Tu (Gc = 1)", value=not fb_on)
        cmp_vg = st.checkbox("Compare Vg = 36 / 48 / 60 V", value=False)
    traces = []
    if fb_on:
        traces.append((f"T, Vg = {conv.Vg:g} V", f, T, BLUE, "solid"))
        if cmp_vg:
            for vg, col, dash in ((48.0, ORANGE, "dash"), (60.0, AQUA, "dashdot")):
                if vg > conv.V and vg != conv.Vg:
                    traces.append((f"T, Vg = {vg:g} V", f, conv.Tu(s, Vg=vg) * Gc_of(s), col, dash))
    if show_tu or not fb_on:
        traces.append(("Tu (Gc = 1)", f, conv.Tu(s), GRAY, "dot"))
    marks = [(mg["fc"], f"fc = {fmt_f(mg['fc'])}")] if fb_on and np.isfinite(mg["fc"]) else []
    with colA:
        fig = bode_figure(traces, "|T| (dB)", marks=marks)
        fig.add_hline(y=0, line=dict(color=INK, width=1), row=1, col=1)
        fig.add_hline(y=-180, line=dict(color=INK, width=1), row=2, col=1)
        st.plotly_chart(fig, width="stretch")
    with colB:
        rows = []
        vgs = [conv.Vg] + ([v for v in (48.0, 60.0) if v > conv.V and v != conv.Vg] if cmp_vg else [])
        for vg in vgs:
            m = margins(f, conv.Tu(s, Vg=vg) * Gc_of(s)) if fb_on else margins(f, conv.Tu(s, Vg=vg))
            rows.append({"Vg (V)": vg, "fc": fmt_f(m["fc"]), "PM (°)": round(m["pm"], 1),
                         "GM (dB)": "∞" if not np.isfinite(m["gm_db"]) else round(m["gm_db"], 1)})
        st.dataframe(rows, hide_index=True)
        st.caption("PM = 180° + ∠T(fc). GM is measured where ∠T = −180° (∞ if that never "
                   "happens below fs/2).")

# =============================================================================== tab: transient
with tabs[1]:
    left, right = st.columns([1, 3])
    with left:
        scen = st.selectbox("Test", ["Load step", "Line step (Vg)", "Reference step (Vref)"])
        if scen == "Load step":
            I1 = st.number_input("Load current before (A)", 0.05, 100.0, round(conv.V / conv.R, 3))
            I2 = st.number_input("Load current after (A)", 0.05, 100.0, round(0.75 * conv.V / conv.R, 3))
            Vg0, R0, Vref0 = conv.Vg, conv.V / I1, conv.Vref
            ev_kind, ev_val = "R", conv.V / I2
        elif scen == "Line step (Vg)":
            Vg1 = st.number_input("Vg before (V)", 1.0, 200.0, 48.0)
            Vg2 = st.number_input("Vg after (V)", 1.0, 200.0, 60.0)
            Vg0, R0, Vref0 = Vg1, conv.R, conv.Vref
            ev_kind, ev_val = "Vg", Vg2
        else:
            Vr1 = st.number_input("Vref before (V)", 0.5, 20.0, conv.Vref)
            Vr2 = st.number_input("Vref after (V)", 0.5, 20.0, round(conv.Vref * 1.04, 3))
            Vg0, R0, Vref0 = conv.Vg, conv.R, Vr1
            ev_kind, ev_val = "Vref", Vr2
        window_ms = st.slider("Time after the step (ms)", 0.1, 3.0, 0.5, 0.1)
        show_sw = st.toggle("Switching model (real PWM)", value=True)
        show_av = st.toggle("Averaged model", value=True)
        band = st.toggle("Show ±1 % band", value=True)
    t_step = 0.5e-3
    t_end = t_step + window_ms * 1e-3
    events_t = ((t_step, ev_kind, float(ev_val)),)
    ctl_tr = ctl
    if ctl.mode == "open" and not manual_D:
        ctl_tr = replace(ctl, D_open=min(conv.V / Vg0, 1.0))
    ct, kt = conv_tuple(conv), _ctl_tuple(ctl_tr)
    Vg_a = ev_val if ev_kind == "Vg" else Vg0
    Vref_a = ev_val if ev_kind == "Vref" else Vref0
    if ctl_tr.mode == "type3":
        v_target = Vref_a / conv.H
    elif ctl_tr.mode == "prop":
        v_target = ctl_tr.K * Vref_a * Vg_a / (conv.VM + ctl_tr.K * conv.H * Vg_a)
    else:
        v_target = ctl_tr.D_open * Vg_a
    with right:
        if not (show_sw or show_av):
            st.info("Turn on at least one model.")
        else:
            with st.spinner("Simulating…"):
                rs = run_switching(ct, kt, events_t, t_end, Vg0, R0, Vref0) if show_sw else None
                ra = run_averaged(ct, kt, events_t, t_end, Vg0, R0, Vref0) if show_av else None
            fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.05,
                                row_heights=[0.45, 0.28, 0.27])
            t0 = t_step - 0.1e-3

            def add(res, name, color, width, dash, every):
                m = res["t"] >= t0
                t_ms = res["t"][m][::every] * 1e3
                for row, key in ((1, "v"), (2, "iL"), (3, "vc")):
                    fig.add_trace(go.Scattergl(x=t_ms, y=res[key][m][::every], name=name,
                                               legendgroup=name, showlegend=(row == 1),
                                               line=dict(color=color, width=width, dash=dash)),
                                  row=row, col=1)
            if rs is not None:
                add(rs, "switching model", BLUE, 1.2, "solid", 4)
            if ra is not None:
                add(ra, "averaged model", ORANGE, 2.4, "dash", 1)
            if band:
                for y in (1.01 * v_target, 0.99 * v_target):
                    fig.add_hline(y=y, line=dict(color=GRAY, width=1, dash="dot"), row=1, col=1)
            if ctl.mode != "open":
                fig.add_hline(y=conv.VM, line=dict(color=GRAY, width=1, dash="dot"), row=3, col=1)
                fig.add_hline(y=0, line=dict(color=GRAY, width=1, dash="dot"), row=3, col=1)
            fig.add_vline(x=t_step * 1e3, line=dict(color=INK, width=1))
            fig.update_yaxes(title_text="v_out (V)", row=1, col=1)
            fig.update_yaxes(title_text="i_L (A)", row=2, col=1)
            fig.update_yaxes(title_text="v_c (V)", row=3, col=1)
            fig.update_xaxes(title_text="Time (ms)", row=3, col=1)
            fig.update_layout(height=640, template="plotly_white", margin=dict(l=60, r=20, t=30, b=40),
                              legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0))
            st.plotly_chart(fig, width="stretch")
            ref = rs if rs is not None else ra
            met = step_metrics(ref, t_step, v_target, conv.Ts)
            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Peak v_out after step", f"{met['v_max']:.3f} V",
                      delta=f"{(met['v_max'] / v_target - 1) * 100:+.2f} %", delta_color="off")
            m2.metric("Min v_out after step", f"{met['v_min']:.3f} V",
                      delta=f"{(met['v_min'] / v_target - 1) * 100:+.2f} %", delta_color="off")
            settled = met["settle_02"] < (t_end - t_step) - 2 * conv.Ts
            m3.metric("Back within ±0.2 % of target", f"{met['settle_02'] * 1e6:.0f} µs" if settled
                      else f"> {window_ms:g} ms")
            m4.metric("Final value (target)", f"{met['final_mean']:.3f} V", delta=f"target {v_target:.3f} V",
                      delta_color="off")
            if ev_kind == "Vref":
                st.info("Reference step: Vref drives the op-amp + input, so it reaches v_c through "
                        "(1 + Zf/Zi). The lead section of Zf/Zi makes this path fast, which causes the "
                        "overshoot (compare Gr(s) in Problem 9.5). A soft-start ramp on Vref avoids it.")
            else:
                inside = (met["v_max"] <= 1.01 * v_target) and (met["v_min"] >= 0.99 * v_target)
                (st.success if inside else st.warning)(
                    f"v_out {'stays' if inside else 'does NOT stay'} within {v_target:.2f} V ± 1 % "
                    f"({'switching' if rs is not None else 'averaged'} model).")
            if ctl_tr.mode == "open":
                st.caption(f"Open loop with fixed D = {ctl_tr.D_open:.3f}.")
            if not fb_on:
                st.info("Feedback is OFF: the duty cycle cannot react, so a line step moves the output "
                        "by D·ΔVg and a load step leaves only the LC ringing. Turn the loop ON to compare.")
            elif ctl.mode == "prop":
                st.info("With Gc = K there is no integrator, so the output keeps a steady-state error "
                        "of about 1/(1 + T(0)).")

# =============================================================================== tab: ON vs OFF
with tabs[2]:
    st.markdown("Closed-loop transfer functions are the open-loop ones divided by **1 + T** "
                "(Erickson Sec. 9.2). Below fc, |T| ≫ 1 and feedback suppresses disturbances; "
                "above fc it has no effect.")
    which = st.radio("Quantity", ["Line-to-output Gvg (audio susceptibility)", "Output impedance Zo"],
                     horizontal=True)
    if which.startswith("Line"):
        Hol = conv.Gvg(s)
        unit = "|v/vg| (dB)"
    else:
        Hol = conv.Zo(s)
        unit = "|Zo| (dBΩ)"
    tr = [("Feedback OFF (open loop)", f, Hol, GRAY, "dot")]
    if fb_on:
        tr.append(("Feedback ON (closed loop)", f, Hol / (1 + T), BLUE, "solid"))
    fig = bode_figure(tr, unit, height=480)
    st.plotly_chart(fig, width="stretch")
    if fb_on:
        k120 = np.argmin(abs(f - 120))
        att = 20 * np.log10(abs(Hol[k120])) - 20 * np.log10(abs(Hol[k120] / (1 + T[k120])))
        st.metric("Extra attenuation at 120 Hz from the loop", f"{att:.1f} dB")
    else:
        st.info("Turn the feedback loop ON in the sidebar to see the closed-loop curve.")

# =============================================================================== tab: plant
with tabs[3]:
    p = conv.params()
    col1, col2 = st.columns([3, 1])
    with col2:
        which = st.radio("Transfer function", ["Gvd (control-to-output)", "Gvg (line-to-output)",
                                               "Zo (output impedance)"])
        st.dataframe([
            {"Parameter": "Gd0 = Vg", "Value": f"{p['Gd0']:.2f} V ({20 * np.log10(p['Gd0']):.1f} dBV)"},
            {"Parameter": "Gg0 = D", "Value": f"{p['Gg0']:.3f} ({20 * np.log10(p['Gg0']):.1f} dB)"},
            {"Parameter": "f0 (double pole)", "Value": fmt_f(p["f0"])},
            {"Parameter": "Q", "Value": f"{p['Q']:.2f} ({20 * np.log10(p['Q']):.1f} dB)"},
            {"Parameter": "fz (ESR zero)", "Value": fmt_f(p["fz"]) if np.isfinite(p["fz"]) else "none"},
            {"Parameter": "R0 = √(L/C)", "Value": f"{p['R0']:.3f} Ω"},
        ], hide_index=True)
        st.caption("Gvd = Gd0 (1 + s/ωz) / (1 + s/(Qω0) + (s/ω0)²), "
                   "ω0 = 1/√(LC(1 + Ro/R)), Q = 1/(ω0(L/R + Ro·C)), ωz = 1/(Ro·C)")
    with col1:
        if which.startswith("Gvd"):
            fig = bode_figure([("Gvd", f, conv.Gvd(s), BLUE, "solid")], "|Gvd| (dBV)")
        elif which.startswith("Gvg"):
            fig = bode_figure([("Gvg", f, conv.Gvg(s), BLUE, "solid")], "|Gvg| (dB)")
        else:
            fig = bode_figure([("Zo", f, conv.Zo(s), BLUE, "solid")], "|Zo| (dBΩ)")
        st.plotly_chart(fig, width="stretch")

# =============================================================================== tab: compensator
with tabs[4]:
    if ctl.mode != "type3":
        st.info("Select the report design, auto-design or custom R/C values to see the Type-III "
                "compensator. (Current mode: " + ("feedback OFF" if not fb_on else "Gc = K") + ".)")
    else:
        col1, col2 = st.columns([1, 1])
        with col1:
            img = ASSETS / "type3.png"
            if img.exists():
                st.image(str(img), caption="Type-III error amplifier: Gc(s) = Zf(s)/Zi(s)", width="stretch")
            pid = comp.pid()
            st.dataframe([
                {"Component": "R1", "Value": eng(comp.R1, "Ω")}, {"Component": "R2", "Value": eng(comp.R2, "Ω")},
                {"Component": "R3", "Value": eng(comp.R3, "Ω")}, {"Component": "C1", "Value": eng(comp.C1, "F")},
                {"Component": "C2", "Value": eng(comp.C2, "F")}, {"Component": "C3", "Value": eng(comp.C3, "F")},
            ], hide_index=True)
        with col2:
            st.dataframe([
                {"PID parameter": "Gcm = R2C1/(R1(C1+C2))", "Value": f"{pid['Gcm']:.3f} ({20 * np.log10(pid['Gcm']):.1f} dB)"},
                {"PID parameter": "fL = 1/(2πR2C1)", "Value": fmt_f(pid["fL"])},
                {"PID parameter": "fz = 1/(2π(R1+R3)C3)", "Value": fmt_f(pid["fz"])},
                {"PID parameter": "fp1 = 1/(2πR3C3)", "Value": fmt_f(pid["fp1"])},
                {"PID parameter": "fp2 = (C1+C2)/(2πR2C1C2)", "Value": fmt_f(pid["fp2"])},
            ], hide_index=True)
            if design_info:
                st.markdown(
                    f"**Auto-design steps:** ∠Tu(fc) = {design_info['ang_Tu']:.1f}°, "
                    f"|Tu(fc)| = {20 * np.log10(design_info['mag_Tu']):.1f} dB → lead θ = "
                    f"{design_info['theta']:.1f}°, fz = fc·√((1−sinθ)/(1+sinθ)) = {fmt_f(design_info['fz'])}, "
                    f"fp1 = {fmt_f(design_info['fp1'])}, Gcm = {design_info['Gcm']:.3f}.")
            fig = bode_figure([("Gc", f, comp.Gc(s, gbw_hz), BLUE, "solid")], "|Gc| (dB)", height=420)
            st.plotly_chart(fig, width="stretch")

# =============================================================================== tab: circuit
with tabs[5]:
    img = ASSETS / "circuit.png"
    if img.exists():
        st.image(str(img), caption="Complete closed-loop circuit: sensing, error amplifier + PID, PWM modulator",
                 width="stretch")
    st.subheader("Steady-state operating point")
    st.dataframe([
        {"Quantity": "D = V/Vg", "Value": f"{ss['D']:.4f}"},
        {"Quantity": "I = V/R", "Value": f"{ss['I']:.3f} A"},
        {"Quantity": "Ig = D·I", "Value": f"{ss['Ig']:.3f} A"},
        {"Quantity": "P = V·I", "Value": f"{ss['P']:.1f} W"},
        {"Quantity": "Δi_L (peak) = (Vg−V)·D·Ts/(2L)", "Value": f"{ss['diL']:.3f} A"},
        {"Quantity": "i_L max / min", "Value": f"{ss['iL_max']:.3f} / {ss['iL_min']:.3f} A"},
        {"Quantity": "Δv (C, p-p) / Δv (ESR, p-p)", "Value": f"{ss['dv_C_pp'] * 1e3:.1f} / {ss['dv_ESR_pp'] * 1e3:.1f} mV"},
        {"Quantity": "Vc = D·VM", "Value": f"{ss['Vc']:.3f} V"},
        {"Quantity": "H = Vref/V", "Value": f"{conv.H:.4f}"},
        {"Quantity": "K = 2L/(R·Ts) vs Kcrit = 1−D", "Value": f"{ss['K']:.2f} vs {ss['Kcrit']:.3f} → {'CCM' if ss['ccm'] else 'DCM'}"},
    ], hide_index=True)

# =============================================================================== tab: measurement
with tabs[6]:
    st.markdown("The averaged model ignores the switching ripple and the PWM sampling. Here the loop gain "
                "is **measured on the switching model**, the same way a network analyzer does it in the lab: "
                "a small sine is injected between the sensor buffer and the compensator input, and "
                "T = −v̂y/v̂x is read at that frequency (Erickson Sec. 9.6).")
    if not fb_on:
        st.info("Feedback is OFF: there is no loop gain to measure.")
    else:
        npts = st.select_slider("Number of frequencies", options=[6, 10, 14], value=10)
        if st.button("Run measurement (takes a few seconds)"):
            fmax = min(0.45 * conv.fs, 70e3)
            freqs = tuple(np.round(np.logspace(np.log10(1e3), np.log10(fmax), npts), -2))
            with st.spinner("Injecting sine waves into the switching model…"):
                fm, Tm = run_injection(conv_tuple(conv), _ctl_tuple(ctl), freqs)
            fig = bode_figure([("averaged model", f, T, BLUE, "solid")], "|T| (dB)")
            fig.add_trace(go.Scatter(x=fm, y=20 * np.log10(np.abs(Tm)), mode="markers",
                                     name="measured on switching model",
                                     marker=dict(size=9, color="white", line=dict(color=INK, width=2))),
                          row=1, col=1)
            fig.add_trace(go.Scatter(x=fm, y=np.degrees(np.angle(Tm)), mode="markers", showlegend=False,
                                     marker=dict(size=9, color="white", line=dict(color=INK, width=2))),
                          row=2, col=1)
            fig.add_hline(y=0, line=dict(color=INK, width=1), row=1, col=1)
            st.plotly_chart(fig, width="stretch")
            mag = np.abs(Tm)
            idx = np.where(np.diff(np.sign(mag - 1)))[0]
            if len(idx):
                i = idx[-1]
                a = -np.log10(mag[i]) / (np.log10(mag[i + 1]) - np.log10(mag[i]))
                fcm = 10 ** (np.log10(fm[i]) + a * (np.log10(fm[i + 1]) - np.log10(fm[i])))
                ph = np.degrees(np.angle(Tm[i])) + a * (np.degrees(np.angle(Tm[i + 1])) - np.degrees(np.angle(Tm[i])))
                st.metric("Measured crossover / phase margin", f"{fmt_f(fcm)} / {180 + ph:.1f}°")
            st.caption("The measured crossover is lower than the averaged one because the ripple on v_c adds to "
                       "the ramp slope and lowers the effective PWM gain below 1/VM.")

# =============================================================================== tab: about
with tabs[7]:
    st.markdown(
        """
**What this app does**

* **Plant**: buck converter small-signal model with capacitor ESR (Gvd, Gvg, Zo).
* **Loop gain**: T = Gc · (1/VM) · Gvd · H, with crossover frequency, phase margin and gain margin.
* **Compensator**: PID realized as a Type-III op-amp error amplifier, either the report design,
  an automatic design for any target fc / phase margin (Erickson Sec. 9.5.3), or your own R/C values.
* **Transient simulation**: a cycle-by-cycle *switching* model (real PWM comparator, ideal switch and diode,
  ESR, the op-amp network) and the *averaged* large-signal model, for load, line and reference steps.
* **Feedback ON/OFF**: compare the closed loop with a fixed-duty open loop.

**Report design**: H = 5/12, R1 = 10.0 kΩ, R2 = 40.2 kΩ, R3 = 698 Ω, C1 = 1.1 nF, C2 = 27 pF, C3 = 1.6 nF
→ fc ≈ 34.3 kHz, phase margin ≈ 55.8° at Vg = 36 V.

**Assumptions**: ideal switch and diode, ideal sensor buffer, single-pole op amp (GBW) in the frequency
domain and an ideal op amp in the time domain, trailing-edge naturally sampled PWM. The averaged model
assumes CCM; the switching model also handles DCM.
"""
    )
    st.markdown(f"**Project files**: [GitHub repository]({REPO}) · "
                f"[design report (PDF)]({REPO}/blob/main/report/Project_Buck_Feedback_Design.pdf) · "
                f"[analysis scripts]({REPO}/tree/main/analysis)")
