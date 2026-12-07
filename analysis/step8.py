"""Step 8: closed-loop time-domain verification (switching model + averaged model)."""
import numpy as np, json
from style import *
from plant import *
from final_design import C_std
from sim import simulate, simulate_avg
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "report", "latex", "figs") + os.sep
BB = dict(fc="white", ec="none", pad=0.8, alpha=0.9)
t_step, t_end = 1.0e-3, 2.2e-3

def cycle_avg(t, x):
    n = int(round(Ts/(t[1]-t[0])))
    k = len(x)//n
    return t[:k*n].reshape(k, n)[:, -1], x[:k*n].reshape(k, n).mean(axis=1)

def metrics(t, v, t0):
    tc, vc = cycle_avg(t, v)
    m = tc > t0
    dev = vc[m] - V
    i = np.argmax(abs(dev)); pk = dev[i]; t_pk = tc[m][i] - t0
    def settle(band):
        out = np.where(abs(dev) > band)[0]
        return (tc[m][out[-1]] - t0) if len(out) else 0.0
    pre = (tc > t0 - 0.2e-3) & (tc < t0)
    post = tc > t_end - 0.2e-3
    return dict(peak_dev=pk, t_peak=t_pk, settle_1pct=settle(0.01*V), settle_02pct=settle(0.002*V),
                pre_mean=vc[pre].mean(), post_mean=vc[post].mean(),
                inst_max=v[t > t0].max(), inst_min=v[t > t0].min(), ripple_pp_post=np.ptp(v[t > t_end-0.1e-3]))

def run(name, events, Vg0, Rl0, ttl, fname, ilim, vclim):
    rs = simulate(C_std, events, t_end, Vg0, Rl0)
    ra = simulate_avg(C_std, events, t_end, Vg0, Rl0)
    fig, axs = plt.subplots(3, 1, figsize=(6.4, 5.4), sharex=True, gridspec_kw=dict(hspace=0.1, height_ratios=[1.5, 1, 1]))
    ms = 1e3
    w = (rs["t"] > 0.95e-3) & (rs["t"] < 1.30e-3)
    wa = (ra["t"] > 0.95e-3) & (ra["t"] < 1.30e-3)
    a = axs[0]
    a.plot(rs['t'][w]*ms, rs['v'][w], color=BLUE, lw=0.8, label="switching model", rasterized=True)
    a.plot(ra['t'][wa]*ms, ra['v'][wa], color=ORANGE, lw=1.6, ls="--", label="averaged model")
    for y in (V*1.01, V*0.99): a.axhline(y, color=INK2, lw=0.7, ls=":")
    a.text(0.955, V*1.01, r"$+1\%$", fontsize=7.5, va="bottom", bbox=BB); a.text(0.955, V*0.99, r"$-1\%$", fontsize=7.5, va="top", bbox=BB)
    a.set_ylabel(r"$v_{out}$ (V)"); a.set_ylim(V*0.985, V*1.015); a.legend(loc="upper right", ncol=2)
    a.set_title(ttl, fontsize=9, color=INK, loc="left")
    a = axs[1]
    a.plot(rs['t'][w]*ms, rs['iL'][w], color=BLUE, lw=0.8, rasterized=True)
    a.plot(ra['t'][wa]*ms, ra['iL'][wa], color=ORANGE, lw=1.6, ls="--")
    a.set_ylabel(r"$i_L$ (A)"); a.set_ylim(*ilim)
    a = axs[2]
    a.plot(rs['t'][w]*ms, rs['vc'][w], color=BLUE, lw=0.8, rasterized=True)
    a.plot(ra['t'][wa]*ms, ra['vc'][wa], color=ORANGE, lw=1.6, ls="--")
    a.set_ylabel(r"$v_c$ (V)"); a.set_ylim(*vclim); a.set_xlabel("Time (ms)")
    for a in axs: a.axvline(t_step*ms, color=INK, lw=0.6); a.set_xlim(0.95, 1.30)
    fig.savefig(OUT + fname, dpi=300); plt.close(fig)
    ms_ = metrics(rs['t'], rs['v'], t_step); ma = metrics(ra['t'], ra['v'], t_step) if False else None
    # averaged-model metrics
    ta, va = ra['t'], ra['v']
    m = ta > t_step; dev = va[m] - V; i = np.argmax(abs(dev))
    out_a = np.where(abs(dev) > 0.01*V)[0]; out_b = np.where(abs(dev) > 0.002*V)[0]
    ma = dict(peak_dev=dev[i], t_peak=ta[m][i]-t_step, settle_1pct=(ta[m][out_a[-1]]-t_step) if len(out_a) else 0.0,
              settle_02pct=(ta[m][out_b[-1]]-t_step) if len(out_b) else 0.0)
    # duty cycles before/after
    D = rs['D']; pre = D[(D[:, 0] > t_step-0.2e-3) & (D[:, 0] < t_step), 1].mean(); post = D[D[:, 0] > t_end-0.2e-3, 1].mean()
    print(name, "switching:", {k: round(float(v), 6) for k, v in ms_.items()}, "\n   averaged:", {k: round(float(v), 6) for k, v in ma.items()}, "\n   D pre/post", pre, post)
    return dict(sw=ms_, avg=ma, D_pre=pre, D_post=post)

res = {}
res['line'] = run("Vg 48->60 V", [(t_step, 'Vg', 60.0)], 48.0, R, r"Input-voltage step $V_g$: 48 V $\rightarrow$ 60 V at $t=1$ ms ($R=3\ \Omega$)", "step_vg.pdf", (3.4, 4.6), (0.0, 0.45))
res['load'] = run("Iload 4->3 A", [(t_step, 'Rl', 4.0)], 36.0, R, r"Load step $I$: 4 A $\rightarrow$ 3 A at $t=1$ ms ($R$: 3 $\rightarrow$ 4 $\Omega$, $V_g=36$ V)", "step_load.pdf", (2.4, 4.6), (-0.25, 0.65))
json.dump(res, open(OUT + "results_step8.json", "w"), indent=1, default=float)
