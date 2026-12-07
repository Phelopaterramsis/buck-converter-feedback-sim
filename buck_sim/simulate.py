"""Time-domain simulation of the closed-loop buck converter.

Switching model (cycle by cycle)
    ideal switch + diode, L, C with ESR Ro, resistive load R, buffered divider H,
    error amplifier / compensator, trailing-edge PWM comparator (0..VM sawtooth).
    Each switch state is a linear circuit integrated exactly with the matrix
    exponential; the turn-off instant is found by bisection. If the inductor
    current reaches zero during the off-time the diode blocks (DCM guard).

Averaged model
    same circuit with the switch replaced by its duty cycle d = vc/VM (CCM).

State vector  x = [iL, vC, vC3, vC1, x2]   (x2 = voltage across C2 = Vref - vc)
Input vector  u = [Vg, Vref, vz]           (vz = injected voltage for loop-gain measurement)
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from .compensator import TypeIII
from .model import Converter, PI


@dataclass(frozen=True)
class Controller:
    """mode = 'type3' (op-amp PID), 'prop' (error amp with gain K, i.e. Gc = K) or
    'open' (feedback OFF: fixed duty cycle D_open)."""
    mode: str = "type3"
    comp: TypeIII | None = None
    K: float = 1.0
    D_open: float = 1 / 3


@dataclass(frozen=True)
class Event:
    t: float      # time (s)
    kind: str     # 'Vg', 'R' or 'Vref'
    value: float


# ----------------------------------------------------------------------------- matrices
def _out_coeffs(conv: Converter, Rl: float):
    a = Rl * conv.Ro / (Rl + conv.Ro)
    b = Rl / (Rl + conv.Ro)
    return a, b                    # v = a*iL + b*vC


def _matrices(conv: Converter, ctl: Controller, Rl: float, q: float):
    a, b = _out_coeffs(conv, Rl)
    A = np.zeros((5, 5))
    B = np.zeros((5, 3))
    A[0, 0] = -a / conv.L
    A[0, 1] = -b / conv.L
    B[0, 0] = q / conv.L
    A[1, 0] = (1 - a / Rl) / conv.C
    A[1, 1] = -b / (Rl * conv.C)
    if ctl.mode == "type3":
        c = ctl.comp
        vs = conv.H * np.array([a, b, 0, 0, 0])            # buffered sensor output
        i1 = vs / c.R1
        i1u = np.array([0, -1 / c.R1, 1 / c.R1])
        i3 = vs / c.R3 + np.array([0, 0, -1 / c.R3, 0, 0])
        i3u = np.array([0, -1 / c.R3, 1 / c.R3])
        i2 = np.array([0, 0, 0, -1 / c.R2, 1 / c.R2])
        A[2], B[2] = i3 / c.C3, i3u / c.C3
        A[3] = i2 / c.C1
        A[4], B[4] = (i1 + i3 - i2) / c.C2, (i1u + i3u) / c.C2
    return A, B


def _vc_map(conv: Converter, ctl: Controller, Rl: float):
    """vc = cx @ x + cu @ u + c0."""
    a, b = _out_coeffs(conv, Rl)
    if ctl.mode == "type3":
        return np.array([0, 0, 0, 0, -1.0]), np.array([0, 1.0, 0]), 0.0
    if ctl.mode == "prop":
        K, H = ctl.K, conv.H
        return np.array([-K * H * a, -K * H * b, 0, 0, 0]), np.array([0, K, -K]), 0.0
    return np.zeros(5), np.zeros(3), ctl.D_open * conv.VM


class _Disc:
    def __init__(self, A, B):
        self.M = np.zeros((8, 8))
        self.M[:5, :5] = A
        self.M[:5, 5:] = B

    def step(self, tau):
        E = expm(self.M * tau)
        return E[:5, :5], E[:5, 5:]


# ----------------------------------------------------------------------- initial state
def initial_state(conv: Converter, ctl: Controller, Vg: float, Rl: float, Vref: float):
    """Averaged steady state (CCM) used as the starting point."""
    if ctl.mode == "type3":
        v = Vref / conv.H
    elif ctl.mode == "prop":
        v = ctl.K * Vref * Vg / (conv.VM + ctl.K * conv.H * Vg)
    else:
        v = ctl.D_open * Vg
    v = float(np.clip(v, 0.0, Vg))
    D = v / Vg
    vc = D * conv.VM
    iL = v / Rl
    a, b = _out_coeffs(conv, Rl)
    vC = (v - a * iL) / b
    x2 = Vref - vc
    return np.array([iL, vC, 0.0, x2, x2])


# ------------------------------------------------------------------- switching model
def simulate_switching(conv: Converter, ctl: Controller, t_end: float, events=(),
                       nsub: int = 100, vz=None, Vg0=None, R0=None, Vref0=None) -> dict:
    Vg = conv.Vg if Vg0 is None else Vg0
    Rl = conv.R if R0 is None else R0
    Vref = conv.Vref if Vref0 is None else Vref0
    Ts = conv.Ts
    dt = Ts / nsub
    x = initial_state(conv, ctl, Vg, Rl, Vref)
    ev = sorted(events, key=lambda e: e.t)
    cache = {}

    def get(Rl_, q):
        key = (Rl_, q)
        if key not in cache:
            A, B = _matrices(conv, ctl, Rl_, q)
            d = _Disc(A, B)
            P, G = d.step(dt)
            cache[key] = (d, P, G)
        return cache[key]

    n_cyc = int(round(t_end / Ts))
    N = n_cyc * nsub
    T_ = np.empty(N); V_ = np.empty(N); IL_ = np.empty(N); VC_ = np.empty(N)
    D_ = np.empty((n_cyc, 2))
    k = 0
    for n in range(n_cyc):
        t0 = n * Ts
        while ev and ev[0].t <= t0 + 1e-15:
            e = ev.pop(0)
            if e.kind == "Vg":
                Vg = e.value
            elif e.kind == "R":
                Rl = e.value
            elif e.kind == "Vref":
                Vref = e.value
        a, b = _out_coeffs(conv, Rl)
        cx, cu, c0 = _vc_map(conv, ctl, Rl)
        don, doff = get(Rl, 1.0), get(Rl, 0.0)

        def u_at(j):
            return np.array([Vg, Vref, vz(t0 + (j + 0.5) * dt) if vz else 0.0])

        def vc_of(x_, u_):
            return cx @ x_ + cu @ u_ + c0

        def rec(j, x_, u_):
            nonlocal k
            T_[k] = t0 + j * dt
            V_[k] = a * x_[0] + b * x_[1]
            IL_[k] = x_[0]
            VC_[k] = vc_of(x_, u_)
            k += 1

        j = 0
        tau_on = 0.0
        if vc_of(x, u_at(0)) > 0:                     # switch turns on at the start of the period
            while j < nsub:
                u = u_at(j)
                xn = don[1] @ x + don[2] @ u
                if vc_of(xn, u) - conv.VM * (j + 1) / nsub <= 0:
                    lo, hi = 0.0, dt                     # turn-off inside this sub-step
                    for _ in range(30):
                        mid = 0.5 * (lo + hi)
                        P, G = don[0].step(mid)
                        xm = P @ x + G @ u
                        if vc_of(xm, u) - conv.VM * (j * dt + mid) / Ts > 0:
                            lo = mid
                        else:
                            hi = mid
                    P, G = don[0].step(hi)
                    x = P @ x + G @ u
                    tau_on = j * dt + hi
                    P, G = doff[0].step(dt - hi)
                    x = P @ x + G @ u
                    if x[0] < 0:
                        x[0] = 0.0
                    j += 1
                    rec(j, x, u)
                    break
                x = xn
                j += 1
                rec(j, x, u)
            else:
                tau_on = Ts
        while j < nsub:
            u = u_at(j)
            x = doff[1] @ x + doff[2] @ u
            if x[0] < 0:                                 # diode blocks: DCM
                x[0] = 0.0
            j += 1
            rec(j, x, u)
        D_[n] = (t0, tau_on / Ts)
    return dict(t=T_[:k], v=V_[:k], iL=IL_[:k], vc=VC_[:k], D=D_)


# --------------------------------------------------------------------- averaged model
def simulate_averaged(conv: Converter, ctl: Controller, t_end: float, events=(),
                      npts: int = 4000, Vg0=None, R0=None, Vref0=None) -> dict:
    Vg0 = conv.Vg if Vg0 is None else Vg0
    R0 = conv.R if R0 is None else R0
    Vref0 = conv.Vref if Vref0 is None else Vref0
    ev = sorted(events, key=lambda e: e.t)

    def pars(t):
        Vg, Rl, Vref = Vg0, R0, Vref0
        for e in ev:
            if t >= e.t:
                if e.kind == "Vg":
                    Vg = e.value
                elif e.kind == "R":
                    Rl = e.value
                else:
                    Vref = e.value
        return Vg, Rl, Vref

    def rhs(t, x, Vg, Rl, Vref, M):
        A1, B1, A0, B0, cx, cu, c0 = M
        u = np.array([Vg, Vref, 0.0])
        d = np.clip((cx @ x + cu @ u + c0) / conv.VM, 0.0, 1.0)
        return d * (A1 @ x + B1 @ u) + (1 - d) * (A0 @ x + B0 @ u)

    x = initial_state(conv, ctl, Vg0, R0, Vref0)
    bounds = [0.0] + [e.t for e in ev if 0 < e.t < t_end] + [t_end]
    T_, V_, IL_, VC_ = [], [], [], []
    for t_a, t_b in zip(bounds[:-1], bounds[1:]):
        Vg, Rl, Vref = pars(0.5 * (t_a + t_b))
        A1, B1 = _matrices(conv, ctl, Rl, 1.0)
        A0, B0 = _matrices(conv, ctl, Rl, 0.0)
        cx, cu, c0 = _vc_map(conv, ctl, Rl)
        M = (A1, B1, A0, B0, cx, cu, c0)
        te = np.linspace(t_a, t_b, max(3, int(npts * (t_b - t_a) / t_end)))
        sol = solve_ivp(rhs, (t_a, t_b), x, t_eval=te, args=(Vg, Rl, Vref, M),
                        method="LSODA", rtol=1e-7, atol=1e-9, max_step=conv.Ts / 4)
        a, b = _out_coeffs(conv, Rl)
        u = np.array([Vg, Vref, 0.0])
        T_.append(sol.t)
        V_.append(a * sol.y[0] + b * sol.y[1])
        IL_.append(sol.y[0])
        VC_.append(cx @ sol.y + cu @ u + c0)
        x = sol.y[:, -1]
    return dict(t=np.concatenate(T_), v=np.concatenate(V_), iL=np.concatenate(IL_),
                vc=np.concatenate(VC_))


# ------------------------------------------------------------- loop-gain measurement
def measure_loop_gain(conv: Converter, ctl: Controller, f_inj: float, amp: float = 2e-3,
                      t_settle: float = 1.0e-3, n_meas: int = 280, nsub: int = 100):
    """Voltage injection between the sensor buffer (Z1 = 0) and the compensator input,
    so Tv = T exactly (Erickson Sec. 9.6). Returns (f_used, T) with T = -Vy/Vx."""
    if ctl.mode == "open":
        raise ValueError("The loop is open: there is no loop gain to measure.")
    Ts = conv.Ts
    Tw = n_meas * Ts
    f_inj = max(1, int(round(f_inj * Tw))) / Tw
    vz = lambda t: amp * np.sin(2 * PI * f_inj * t) if t > 0.2e-3 else 0.0
    r = simulate_switching(conv, ctl, t_settle + Tw, nsub=nsub, vz=vz)
    dt = Ts / nsub
    m = r["t"] > t_settle + 1e-12
    t = r["t"][m][: n_meas * nsub]
    vy = conv.H * r["v"][m][: n_meas * nsub]
    vx = vy + np.array([vz(tt - dt / 2) for tt in t])
    e = np.exp(-2j * PI * f_inj * t)
    return f_inj, -np.sum(vy * e) / np.sum(vx * e)


# ------------------------------------------------------------------------- metrics
def step_metrics(res: dict, t_step: float, v_final: float, Ts: float) -> dict:
    """Peak deviation, minimum, time to stay within +/-0.2 % and +/-1 % (period-averaged)."""
    t, v = res["t"], res["v"]
    after = t > t_step
    if not after.any():
        return {}
    dt = t[1] - t[0]
    n = max(1, int(round(Ts / dt)))
    k = len(v) // n
    tc = t[: k * n].reshape(k, n)[:, -1]
    vc = v[: k * n].reshape(k, n).mean(axis=1)
    m = tc > t_step
    dev = vc[m] - v_final

    def settle(band):
        out = np.where(np.abs(dev) > band)[0]
        return (tc[m][out[-1]] - t_step) if len(out) else 0.0

    return dict(
        v_max=float(v[after].max()), v_min=float(v[after].min()),
        peak_dev=float(dev[np.argmax(np.abs(dev))]),
        settle_02=float(settle(0.002 * v_final)), settle_1=float(settle(0.01 * v_final)),
        final_mean=float(vc[m][-max(1, len(vc[m]) // 10):].mean()),
        ripple_pp=float(np.ptp(v[t > t[-1] - 5 * Ts])),
    )
