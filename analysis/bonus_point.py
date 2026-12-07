"""Bonus point (announced in class): crossover frequency fc >= 1 kHz with all other requirements met.
Figure: loop gain T for Vg = 36/48/60 V with the 1 kHz threshold marked, plus the switching-model
measurement at 36 V (saved by figures.py). Writes bonus_fc.pdf and bonus_point.json."""
import json
import os

import numpy as np

from style import *  # noqa: F401,F403  (plt, colors, bode_axes)
from final_design import C_std, loop_T, xover

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "report", "latex", "figs") + os.sep
BB = dict(fc="white", ec="none", pad=0.8, alpha=0.9)
F_BONUS = 1e3

f = np.logspace(1, np.log10(70e3), 4000)
s = 2j * np.pi * f
db = lambda x: 20 * np.log10(abs(x))  # noqa: E731
ph = lambda x: np.degrees(np.unwrap(np.angle(x)))  # noqa: E731

res = {"threshold_Hz": F_BONUS, "cases": {}}
fig, a1, a2 = bode_axes(h=4.4)
for a in (a1, a2):
    a.axvspan(f[0], F_BONUS, color="#ececec", lw=0, zorder=0)
    a.axvline(F_BONUS, color=INK, lw=1.1, ls="--", zorder=1)
for Vg, col, ls in ((36, BLUE, "-"), (48, ORANGE, "--"), (60, AQUA, "-.")):
    T = loop_T(s, C_std, Vg, gbw=40e6)
    a1.plot(f, db(T), color=col, ls=ls, lw=1.4, label=rf"$V_g={Vg}$ V (averaged, OPA1612)")
    a2.plot(f, ph(T), color=col, ls=ls, lw=1.4)
    fc, pm = xover(C_std, Vg, gbw=40e6)
    T1k = loop_T(np.array([2j * np.pi * F_BONUS]), C_std, Vg, gbw=40e6)[0]
    res["cases"][str(Vg)] = dict(fc=fc, pm=pm, T1k_dB=float(db(T1k)), T1k_deg=float(np.degrees(np.angle(T1k))))
    a1.plot([fc], [0], "o", ms=4, color=col, zorder=4)

rb = json.load(open(OUT + "results_bode.json"))
m = np.array(rb["meas"])
a1.plot(m[:, 0], m[:, 1], "o", ms=4.5, mfc="white", mec=INK, mew=1.0, zorder=5,
        label=r"switching model, measured, $V_g=36$ V")
a2.plot(m[:, 0], m[:, 2], "o", ms=4.5, mfc="white", mec=INK, mew=1.0, zorder=5)
res["meas_1k"] = dict(f=m[0, 0], dB=m[0, 1], deg=m[0, 2])
res["sw_fc_36"] = rb["rows"]["36"]["sw_fc"]
res["sw_pm_36"] = rb["rows"]["36"]["sw_pm"]

a1.axhline(0, color=INK, lw=0.6)
a2.axhline(-180, color=INK, lw=0.6)
a2.axhline(-150, color=INK2, lw=0.9, ls=":")
a2.text(12, -146, r"$\varphi_m = 30^\circ$ limit ($\angle T = -150^\circ$)", fontsize=7.5, bbox=BB)
a1.text(13, -32, "below the bonus\nthreshold", fontsize=7.5, color=INK2, va="bottom")
a1.text(F_BONUS * 1.08, 80, r"$\mathbf{1\ kHz}$ (bonus threshold)", fontsize=7.5, va="center", bbox=BB)
c36 = res["cases"]["36"]
a1.annotate(rf"$\|T(j2\pi\,1\,\mathrm{{kHz}})\| = {c36['T1k_dB']:.1f}$ dB",
            (F_BONUS, c36["T1k_dB"]), xytext=(18, 14), textcoords="offset points", fontsize=7.5,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6), bbox=BB)
a1.annotate(rf"$f_c = {c36['fc']/1e3:.1f}$ kHz at 36 V" + "\n" + rf"switching model: {res['sw_fc_36']/1e3:.1f} kHz",
            (c36["fc"], 0), xytext=(-125, -30), textcoords="offset points", fontsize=7.5,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6), bbox=BB)
a2.annotate("", xy=(c36["fc"], -180), xytext=(c36["fc"], -180 + c36["pm"]),
            arrowprops=dict(arrowstyle="<->", color=INK, lw=0.8))
a2.text(c36["fc"] * 0.92, -170, rf"$\varphi_m={c36['pm']:.1f}^\circ$", fontsize=7.5, ha="right", bbox=BB)
a1.set_ylabel(r"$\|T\|$ (dB)")
a2.set_ylabel(r"$\angle T$ (deg)")
a1.set_ylim(-40, 90)
a2.set_ylim(-200, -60)
a2.set_yticks([-180, -150, -120, -90])
a1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, fontsize=7, frameon=False)
fig.savefig(OUT + "bonus_fc.pdf")
json.dump(res, open(OUT + "bonus_point.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
