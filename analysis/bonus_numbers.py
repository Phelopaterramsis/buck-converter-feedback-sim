"""Numbers and figure for the report's Bonus section, computed with the simulator package
(buck_sim) itself, so the report and the app are guaranteed to agree."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# the simulator package buck_sim lives at the repository root
sys.path.insert(0, os.path.join(HERE, ".."))
from buck_sim import (Controller, Converter, Event, REPORT_DESIGN, components_from_pid,  # noqa: E402
                      design_pid, freq_axis, margins, simulate_averaged, simulate_switching,
                      step_metrics)
from buck_sim.simulate import measure_loop_gain  # noqa: E402
from style import AQUA, BLUE, INK2, ORANGE, plt  # noqa: E402

PI = np.pi
OUT = os.path.join(HERE, "results") + os.sep
os.makedirs(OUT, exist_ok=True)
conv = Converter()
f = freq_axis(10, 0.499 * conv.fs, 20000)
s = 2j * PI * f
res = {}

# ------------------------------------------------------------------ validation
ss = conv.steady_state()
p = conv.params()
res["ss"] = dict(D=ss["D"], diL=ss["diL"], dvC=ss["dv_C_pp"], dvESR=ss["dv_ESR_pp"], K=ss["K"])
res["plant"] = dict(f0=p["f0"], Q=p["Q"], fz=p["fz"])
m = margins(f, conv.Tu(s))
res["Tu"] = dict(fc=m["fc"], pm=m["pm"])
for gbw in (None, 40e6):
    for Vg in (36, 48, 60):
        m = margins(f, conv.Tu(s, Vg=Vg) * REPORT_DESIGN.Gc(s, gbw))
        res[f"T_{Vg}_{'ideal' if gbw is None else 'gbw'}"] = dict(fc=m["fc"], pm=m["pm"],
                                                                 cond=m["conditional"])
T120 = abs(conv.Tu(2j * PI * 120) * REPORT_DESIGN.Gc(2j * PI * 120, 40e6))
res["T120_dB"] = 20 * np.log10(T120)
res["pid"] = REPORT_DESIGN.pid()

pidc = Controller(mode="type3", comp=REPORT_DESIGN)
tE, t0 = 1.6e-3, 1.0e-3
r = simulate_switching(conv, pidc, tE, [Event(t0, "R", 4.0)], Vg0=36, R0=3.0)
res["load"] = step_metrics(r, t0, 12.0, conv.Ts)
r = simulate_switching(conv, pidc, tE, [Event(t0, "Vg", 60.0)], Vg0=48, R0=3.0)
res["line"] = step_metrics(r, t0, 12.0, conv.Ts)

# ------------------------------------------------------------------ what-if studies
# (a) feedback OFF, D held at the value giving 12 V at 48 V, line step 48 -> 60 V
ol = Controller(mode="open", D_open=12 / 48)
r = simulate_switching(conv, ol, 4e-3, [Event(t0, "Vg", 60.0)], Vg0=48)
res["open_line"] = dict(final=float(r["v"][r["t"] > 3.5e-3].mean()), peak=float(r["v"].max()))
# (b) proportional Gc = K = 1
pk = Controller(mode="prop", K=1.0)
r = simulate_switching(conv, pk, 3e-3, Vg0=36)
res["prop_K1"] = dict(v=float(r["v"][r["t"] > 2.5e-3].mean()),
                      theory=1.0 * conv.Vref * 36 / (conv.VM + 1.0 * conv.H * 36))
# (c) ESR removed
c0 = Converter(Ro=0.0)
for gbw in (None, 40e6):
    m = margins(f, c0.Tu(s) * REPORT_DESIGN.Gc(s, gbw))
    res[f"noesr_{'ideal' if gbw is None else 'gbw'}"] = dict(fc=m["fc"], pm=m["pm"])
# (d) reference step 5 -> 5.2 V
r = simulate_switching(conv, pidc, 2.0e-3, [Event(t0, "Vref", 5.2)], Vg0=36)
res["vref"] = dict(final=float(r["v"][r["t"] > 1.8e-3].mean()), peak=float(r["v"].max()),
                   target=5.2 / conv.H)
# (e) light load: R = 60 ohm (0.2 A) -> DCM
cl = Converter(R=60.0)
ssl = cl.steady_state()
r = simulate_switching(cl, pidc, 3e-3, Vg0=36, R0=60.0)
tail = r["t"] > 2.6e-3
res["dcm"] = dict(K=ssl["K"], Kcrit=ssl["Kcrit"], v=float(r["v"][tail].mean()),
                  iLmin=float(r["iL"][tail].min()), iLmax=float(r["iL"][tail].max()),
                  D=float(r["D"][r["D"][:, 0] > 2.6e-3, 1].mean()))
# (f) auto-design pushed to fc* = 60 kHz (> fs/4), with standard values
d60 = design_pid(conv, 60e3, 55)
c60 = components_from_pid(d60).rounded()
m = margins(f, conv.Tu(s) * c60.Gc(s))
res["auto60"] = dict(theta=d60["theta"], fc=m["fc"], pm=m["pm"], cond=m["conditional"],
                     f180=m["f180_cond"], mag180=m["mag180_cond_db"], comp=c60.as_dict())
ctl60 = Controller(mode="type3", comp=c60)
meas = [measure_loop_gain(conv, ctl60, fi) for fi in (30e3, 40e3, 45e3, 50e3, 55e3, 60e3)]
fm = np.array([a for a, _ in meas])
Tm = np.array([b for _, b in meas])
mag = np.abs(Tm)
idx = np.where(np.diff(np.sign(mag - 1)))[0]
if len(idx):
    i = idx[-1]
    a = -np.log10(mag[i]) / (np.log10(mag[i + 1]) - np.log10(mag[i]))
    fcm = 10 ** (np.log10(fm[i]) + a * (np.log10(fm[i + 1]) - np.log10(fm[i])))
    ph = np.degrees(np.angle(Tm[i])) + a * (np.degrees(np.angle(Tm[i + 1])) - np.degrees(np.angle(Tm[i])))
    res["auto60"]["meas_fc"], res["auto60"]["meas_pm"] = fcm, 180 + ph
res["auto60"]["meas"] = [(float(a), float(20 * np.log10(abs(b))), float(np.degrees(np.angle(b))))
                         for a, b in zip(fm, Tm)]
r = simulate_switching(conv, ctl60, 1.6e-3, [Event(t0, "R", 4.0)], Vg0=36, R0=3.0)
res["auto60"]["load"] = step_metrics(r, t0, 12.0, conv.Ts)
# (g) auto-design at the report target (35 kHz, 55 deg) reproduces the report
d35 = design_pid(conv, 35e3, 55)
c35 = components_from_pid(d35)
res["auto35"] = dict(theta=d35["theta"], Gcm=d35["Gcm"], fz=d35["fz"], fp1=d35["fp1"],
                     comp=c35.as_dict(), comp_std=c35.rounded().as_dict())
# (h) single measured point on the report design (as in the app)
fi, Ti = measure_loop_gain(conv, pidc, 28e3)
res["inj28k"] = dict(f=fi, mag_db=20 * np.log10(abs(Ti)), ph=np.degrees(np.angle(Ti)))


# ------------------------------------------------------------------ figure: three controllers
def cyc(r):
    n = 100
    k = len(r["v"]) // n
    return r["t"][: k * n].reshape(k, n)[:, -1], r["v"][: k * n].reshape(k, n).mean(axis=1)


ctls = [("Feedback OFF ($D$ fixed)", None, AQUA, (0, (4, 2))),
        ("Feedback ON, $G_c = K = 1$", pk, ORANGE, (0, (1.2, 1.2))),
        ("Feedback ON, PID (report design)", pidc, BLUE, "-")]
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw=dict(wspace=0.28))
stats = {}
for ax, case in zip(axs, ["line", "load"]):
    for name, c, col, ls in ctls:
        if case == "line":
            cc = c or Controller(mode="open", D_open=12 / 48)
            r = simulate_switching(conv, cc, t0 + 2.0e-3, [Event(t0, "Vg", 60.0)], Vg0=48)
        else:
            cc = c or Controller(mode="open", D_open=12 / 36)
            r = simulate_switching(conv, cc, t0 + 2.0e-3, [Event(t0, "R", 4.0)], Vg0=36, R0=3.0)
        tt, vv = cyc(r)
        ax.plot((tt - t0) * 1e3, vv, color=col, ls=ls, lw=1.4, label=name)
        stats[f"{case}_{name}"] = dict(before=float(vv[tt < t0][-5:].mean()),
                                       after=float(vv[-20:].mean()), vmax=float(vv[tt > t0].max()),
                                       vmin=float(vv[tt > t0].min()))
    ax.axhspan(12 * 0.99, 12 * 1.01, color="#e8e8e8", zorder=0, lw=0)
    ax.set_xlim(-0.2, 2.0)
    ax.set_xlabel("Time after the step (ms)")
axs[0].set_ylabel(r"$\langle v_{out}\rangle_{T_s}$ (V)")
axs[0].set_title(r"Line step $V_g$: $48\to60$ V", fontsize=9)
axs[1].set_title(r"Load step $I$: $4\to3$ A ($V_g = 36$ V)", fontsize=9)
axs[0].set_ylim(11.0, 16.8)
axs[1].set_ylim(10.8, 13.4)
h, lab = axs[0].get_legend_handles_labels()
fig.legend(h, lab, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.07), fontsize=7.5)
fig.savefig(OUT + "bonus_controllers.pdf")
res["fig_stats"] = stats


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


json.dump(clean(res), open(OUT + "bonus_numbers.json", "w"), indent=1)
print(json.dumps(clean(res), indent=1))
