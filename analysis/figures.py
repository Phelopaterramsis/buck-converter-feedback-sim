"""Steps 3 and 5: Bode plots (averaged small-signal model) + switching-model loop-gain measurement."""
import numpy as np, json
from style import *
BB = dict(fc="white", ec="none", pad=0.8, alpha=0.9)
from plant import *
from final_design import C_std, loop_T, xover, realized_pid
from sim import Gc_from_components
from measure_T import measure_T
from sweep_fc import measured_crossover
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "report", "latex", "figs") + os.sep
import os; os.makedirs(OUT, exist_ok=True)
f = np.logspace(1, 6, 4000); s = 2j*pi*f
db = lambda x: 20*np.log10(abs(x))
ph = lambda x: np.degrees(np.unwrap(np.angle(x)))
P = params(36)
f0, fz, Q = P['f0'], P['fz'], P['Q']

def mark_f(a1, a2, fv, label, ymag, color=INK2):
    for a in (a1, a2): a.axvline(fv, color=color, lw=0.7, ls=":")
    a1.annotate(label, (fv, ymag), xytext=(4, 0), textcoords="offset points", fontsize=7.5, color=INK, va="center", bbox=BB)

# ---- Gvd ----
fig, a1, a2 = bode_axes()
a1.plot(f, db(Gvd(s)), color=BLUE); a2.plot(f, ph(Gvd(s)), color=BLUE)
a1.set_ylabel(r"$\|G_{vd}\|$ (dBV)"); a2.set_ylabel(r"$\angle G_{vd}$ (deg)")
a1.set_ylim(-60, 50); a2.set_ylim(-200, 10); a2.set_yticks([-180, -135, -90, -45, 0])
a1.axhline(db(36), color=INK2, lw=0.7, ls="--"); a1.text(15, db(36)+2.5, r"$G_{d0}=V_g=36$ V $\to$ 31.1 dBV", fontsize=7.5, bbox=BB)
mark_f(a1, a2, f0, r"$f_0=2.31$ kHz, $Q=2.01$ (6.05 dB)", 43)
mark_f(a1, a2, fz, r"$f_{z}=169$ kHz (ESR)", -45)
a1.text(2.2e4, -10, r"$-40$ dB/dec", fontsize=7.5, bbox=BB)
fig.savefig(OUT + "gvd.pdf"); plt.close(fig)

# ---- Gvg ----
fig, a1, a2 = bode_axes()
a1.plot(f, db(Gvg(s)), color=BLUE); a2.plot(f, ph(Gvg(s)), color=BLUE)
a1.set_ylabel(r"$\|G_{vg}\|$ (dB)"); a2.set_ylabel(r"$\angle G_{vg}$ (deg)")
a1.set_ylim(-100, 10); a2.set_ylim(-200, 10); a2.set_yticks([-180, -135, -90, -45, 0])
a1.axhline(db(1/3), color=INK2, lw=0.7, ls="--"); a1.text(15, db(1/3)+2.5, r"$G_{g0}=D=1/3$ $\to$ $-9.54$ dB", fontsize=7.5, bbox=BB)
mark_f(a1, a2, f0, r"$f_0=2.31$ kHz", -2)
mark_f(a1, a2, fz, r"$f_{z}=169$ kHz", -80)
a1.text(2.2e4, -55, r"$-40$ dB/dec", fontsize=7.5, bbox=BB)
fig.savefig(OUT + "gvg.pdf"); plt.close(fig)

# ---- Zo ----
fig, a1, a2 = bode_axes()
Z = Zo(s)
a1.plot(f, db(Z), color=BLUE); a2.plot(f, ph(Z), color=BLUE)
a1.set_ylabel(r"$\|Z_o\|$ (dB$\Omega$)"); a2.set_ylabel(r"$\angle Z_o$ (deg)")
a1.set_ylim(-60, 20); a2.set_ylim(-100, 100); a2.set_yticks([-90, -45, 0, 45, 90])
a1.plot(f, db(s*L), color=INK2, lw=0.7, ls="--"); a1.plot(f, db(1/(s*C)), color=INK2, lw=0.7, ls="--")
a1.axhline(db(Ro), color=INK2, lw=0.7, ls="--")
a1.text(30, db(2j*pi*30*L)+3, r"$\omega L$", fontsize=8, bbox=BB); a1.text(1.2e5, db(1/(2j*pi*1.2e5*C))+4, r"$1/\omega C$", fontsize=8, bbox=BB)
a1.text(2.5e5, db(Ro)+2, r"$R_O=20$ m$\Omega$", fontsize=7.5, bbox=BB)
mark_f(a1, a2, f0, r"peak $QR_0 = 2.92\ \Omega$ (9.3 dB$\Omega$)", 12)
fig.savefig(OUT + "zo.pdf"); plt.close(fig)

# ---- uncompensated loop gain ----
fig, a1, a2 = bode_axes()
T = Tu(s)
a1.plot(f, db(T), color=BLUE); a2.plot(f, ph(T), color=BLUE)
a1.set_ylabel(r"$\|T_u\|$ (dB)"); a2.set_ylabel(r"$\angle T_u$ (deg)")
a1.set_ylim(-70, 40); a2.set_ylim(-200, 10); a2.set_yticks([-180, -135, -90, -45, 0])
a1.axhline(0, color=INK, lw=0.6)
fi = f[np.where(np.diff(np.sign(abs(T)-1)))[0][-1]]
pm_u = 180 + np.degrees(np.angle(Tu(2j*pi*fi)))
a1.text(15, db(15)+2.5, r"$T_{u0}=HV_g/V_M=15$ $\to$ 23.5 dB", fontsize=7.5, bbox=BB)
mark_f(a1, a2, fi, rf"$f_c={fi/1e3:.1f}$ kHz, $\varphi_m={pm_u:.1f}^\circ$", 25)
fig.savefig(OUT + "tu.pdf"); plt.close(fig)
res = dict(Tu_fc=fi, Tu_pm=pm_u)

# ---- compensator ----
G = Gc_from_components(s, C_std); p = realized_pid(C_std)
fig, a1, a2 = bode_axes()
a1.plot(f, db(G), color=BLUE); a2.plot(f, ph(G), color=BLUE)
a1.set_ylabel(r"$\|G_c\|$ (dB)"); a2.set_ylabel(r"$\angle G_c$ (deg)")
a1.set_ylim(0, 60); a2.set_ylim(-100, 80); a2.set_yticks([-90, -45, 0, 45])
for fv, lab, y in ((p['fL'], rf"$f_L={p['fL']/1e3:.2f}$ kHz", 54), (p['fz'], rf"$f_z={p['fz']/1e3:.2f}$ kHz", 46), (p['fp1'], rf"$f_{{p1}}={p['fp1']/1e3:.0f}$ kHz", 54)):
    mark_f(a1, a2, fv, lab, y)
mark_f(a1, a2, p['fp2'], "", 46)
a1.annotate(rf"$f_{{p2}}={p['fp2']/1e3:.0f}$ kHz", (p['fp2'], 46), xytext=(4, 0), textcoords="offset points", fontsize=7.5, va="center", bbox=BB)
a1.axhline(db(p['Gcm']), color=INK2, lw=0.7, ls="--"); a1.text(15, db(p['Gcm'])+2, rf"$G_{{cm}}={p['Gcm']:.2f}$ $\to$ {db(p['Gcm']):.1f} dB", fontsize=7.5, bbox=BB)
fig.savefig(OUT + "gc.pdf"); plt.close(fig)

# ---- compensated loop gain (36/48/60 V) + switching-model measurement at 36 V ----
fig, a1, a2 = bode_axes(h=4.2)
styles = ((36, BLUE, "-"), (48, ORANGE, "--"), (60, AQUA, "-."))
for Vg, col, ls in styles:
    T = loop_T(s, C_std, Vg, gbw=40e6)
    a1.plot(f, db(T), color=col, ls=ls, label=rf"$V_g={Vg}$ V")
    a2.plot(f, ph(T), color=col, ls=ls)
fm = [1e3, 2e3, 3e3, 5e3, 7e3, 10e3, 15e3, 20e3, 25e3, 30e3, 35e3, 40e3, 50e3, 60e3]
meas = [measure_T(C_std, 36, fi) for fi in fm]
mf = np.array([m[0] for m in meas]); mT = np.array([m[1] for m in meas])
a1.plot(mf, db(mT), "o", ms=4.5, mfc="white", mec=INK, mew=1.0, label=r"switching model, $V_g=36$ V")
a2.plot(mf, np.degrees(np.angle(mT)), "o", ms=4.5, mfc="white", mec=INK, mew=1.0)
a1.axhline(0, color=INK, lw=0.6); a2.axhline(-180, color=INK, lw=0.6)
a1.set_ylabel(r"$\|T\|$ (dB)"); a2.set_ylabel(r"$\angle T$ (deg)")
a1.set_ylim(-40, 90); a2.set_ylim(-200, -60); a2.set_yticks([-180, -150, -120, -90])
a1.legend(loc="lower left")
fc36, pm36 = xover(C_std, 36, gbw=40e6)
a2.annotate("", xy=(fc36, -180), xytext=(fc36, -180+pm36), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.8))
a2.text(fc36*0.93, -165, rf"$\varphi_m={pm36:.1f}^\circ$", fontsize=7.5, ha="right", bbox=BB)
a1.annotate(rf"$f_c={fc36/1e3:.1f}$ kHz", (fc36, 0), xytext=(-70, -18), textcoords="offset points", fontsize=7.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
fig.savefig(OUT + "tc.pdf"); plt.close(fig)

rows = {}
for Vg in (36, 48, 60):
    a = xover(C_std, Vg); g = xover(C_std, Vg, gbw=40e6)
    m = measured_crossover(C_std, Vg, 15e3, 0.49*fs)
    rows[Vg] = dict(avg_fc=a[0], avg_pm=a[1], opa_fc=g[0], opa_pm=g[1], sw_fc=m[0], sw_pm=m[1])
    print(Vg, rows[Vg])
res['rows'] = rows
res['T120'] = float(db(loop_T(2j*pi*120, C_std, 36, gbw=40e6)))
res['meas'] = [(float(a), float(db(b)), float(np.degrees(np.angle(b)))) for a, b in zip(mf, mT)]
json.dump(res, open(OUT + "results_bode.json", "w"), indent=1, default=float)
print(res['Tu_fc'], res['Tu_pm'], res['T120'])
