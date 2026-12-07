"""Cycle-by-cycle switching simulation of the closed-loop buck converter
(ideal switch/diode, capacitor ESR, Type-III op-amp compensator with ideal op amp,
unity-gain buffered divider H, trailing-edge PWM comparator with 0..VM sawtooth)."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from plant import *

def components_from_pid(Gcm, fL, fz, fp1, fp2, R1=10e3):
    wL, wz, wp1, wp2 = (2*pi*x for x in (fL, fz, fp1, fp2))
    R3 = R1/(wp1/wz - 1)
    C3 = 1/(wp1*R3)
    k = 1 - wL/wp2
    R2 = Gcm*R1/k
    C1 = 1/(wL*R2)
    C2 = C1*(1-k)/k
    return dict(R1=R1, R2=R2, R3=R3, C1=C1, C2=C2, C3=C3)

def Gc_from_components(s, c):
    Zf = (1 + s*c['R2']*c['C1'])/(s*(c['C1']+c['C2'])*(1 + s*c['R2']*c['C1']*c['C2']/(c['C1']+c['C2'])))
    Zi = c['R1']*(1 + s*c['R3']*c['C3'])/(1 + s*(c['R1']+c['R3'])*c['C3'])
    return Zf/Zi

def matrices(c, Rl, q):
    """x = [iL, vC, vC3, vC1, x2], u = [Vg, Vref, vz]; vc = Vref - x2; vz = injected voltage in series with the compensator input."""
    R1, R2, R3, C1, C2, C3 = (c[k] for k in ('R1', 'R2', 'R3', 'C1', 'C2', 'C3'))
    a = Rl*Ro/(Rl+Ro); b = Rl/(Rl+Ro)          # v = a*iL + b*vC
    A = np.zeros((5, 5)); B = np.zeros((5, 3))
    # inductor
    A[0, 0] = -a/L; A[0, 1] = -b/L; B[0, 0] = q/L
    # capacitor: (iL - v/Rl)/C
    A[1, 0] = (1 - a/Rl)/C; A[1, 1] = -b/(Rl*C)
    # sensed vs = H v ; i1=(vs-Vref)/R1 ; i3=(vs-Vref-vC3)/R3 ; i2=(x2-vC1)/R2
    vs = H*np.array([a, b, 0, 0, 0])
    i1 = vs/R1; i1u = np.array([0, -1/R1, 1/R1])
    i3 = vs/R3 + np.array([0, 0, -1/R3, 0, 0]); i3u = np.array([0, -1/R3, 1/R3])
    i2 = np.array([0, 0, 0, -1/R2, 1/R2]); i2u = np.zeros(3)
    A[2] = i3/C3; B[2] = i3u/C3
    A[3] = i2/C1; B[3] = i2u/C1
    A[4] = (i1 + i3 - i2)/C2; B[4] = (i1u + i3u - i2u)/C2
    return A, B

class Disc:
    def __init__(self, A, B):
        self.M = np.zeros((8, 8)); self.M[:5, :5] = A; self.M[:5, 5:] = B
    def step(self, tau):
        E = expm(self.M*tau); return E[:5, :5], E[:5, 5:]

def vout(x, Rl):
    return (Rl*Ro*x[0] + Rl*x[1])/(Rl+Ro)

def init_state(c, Vg, Rl):
    D = V/Vg
    iL = V/Rl
    vc = D*VM
    x2 = Vref - vc
    vC = V - Ro*0  # iC = 0 average
    # v = a iL + b vC must equal V  -> vC
    a = Rl*Ro/(Rl+Ro); b = Rl/(Rl+Ro)
    vC = (V - a*iL)/b
    return np.array([iL, vC, 0.0, x2, x2])

def simulate(c, events, t_end, Vg0, Rl0, nsub=100, record_every=1, vz=None):
    """events: list of (t, 'Vg'|'Rl', value). Returns dict of arrays."""
    Vg, Rl = Vg0, Rl0
    x = init_state(c, Vg, Rl)
    dt = Ts/nsub
    cache = {}
    def get(Rl, q):
        key = (Rl, q)
        if key not in cache:
            A, B = matrices(c, Rl, q); d = Disc(A, B); P, G = d.step(dt)
            cache[key] = (d, P, G)
        return cache[key]
    ev = sorted(events)
    T_, V_, IL_, VC_, D_, VZ_ = [], [], [], [], [], []
    t = 0.0; k = 0
    ncyc = int(round(t_end/Ts))
    for n in range(ncyc):
        t0 = n*Ts
        while ev and ev[0][0] <= t0 + 1e-15:
            _, kind, val = ev.pop(0)
            if kind == 'Vg': Vg = val
            else: Rl = val
        don = get(Rl, 1); doff = get(Rl, 0)
        on = (Vref - x[4]) > 0
        uz = (lambda jj: np.array([Vg, Vref, vz(t0 + (jj+0.5)*dt) if vz else 0.0]))
        VZ_.extend([0.0]*0)
        tau_on = 0.0
        j = 0
        if on:
            while j < nsub:
                u = uz(j)
                xn = don[1] @ x + don[2] @ u
                rn = VM*(j+1)/nsub
                if (Vref - xn[4]) - rn <= 0:
                    # bisection inside [j*dt, (j+1)*dt]
                    lo, hi = 0.0, dt
                    for _ in range(30):
                        mid = 0.5*(lo+hi)
                        P, G = don[0].step(mid); xm = P @ x + G @ u
                        if (Vref - xm[4]) - VM*(j*dt+mid)/Ts > 0: lo = mid
                        else: hi = mid
                    P, G = don[0].step(hi); x = P @ x + G @ u
                    tau_on = j*dt + hi
                    # off for rest of the sub-step
                    P, G = doff[0].step(dt - hi); x = P @ x + G @ u
                    j += 1
                    T_.append(t0 + j*dt); V_.append(vout(x, Rl)); IL_.append(x[0]); VC_.append(Vref - x[4])
                    break
                x = xn; j += 1
                T_.append(t0 + j*dt); V_.append(vout(x, Rl)); IL_.append(x[0]); VC_.append(Vref - x[4])
            else:
                tau_on = Ts
        while j < nsub:
            u = uz(j)
            x = doff[1] @ x + doff[2] @ u
            if x[0] < 0:  # DCM guard (diode blocks): clamp
                x[0] = 0.0
            j += 1
            T_.append(t0 + j*dt); V_.append(vout(x, Rl)); IL_.append(x[0]); VC_.append(Vref - x[4])
        D_.append((t0, tau_on/Ts))
    return dict(t=np.array(T_), v=np.array(V_), iL=np.array(IL_), vc=np.array(VC_), D=np.array(D_))

def simulate_avg(c, events, t_end, Vg0, Rl0, npts=20000):
    """Averaged large-signal model: q -> d = vc/VM (clamped 0..1)."""
    ev = sorted(events)
    def pars(t):
        Vg, Rl = Vg0, Rl0
        for te, kind, val in ev:
            if t >= te:
                if kind == 'Vg': Vg = val
                else: Rl = val
        return Vg, Rl
    def f(t, x):
        Vg, Rl = pars(t)
        A1, B1 = matrices(c, Rl, 1); A0, B0 = matrices(c, Rl, 0)
        d = np.clip((Vref - x[4])/VM, 0, 1)
        u = np.array([Vg, Vref, 0.0])
        return d*(A1 @ x + B1 @ u) + (1-d)*(A0 @ x + B0 @ u)
    x0 = init_state(c, Vg0, Rl0)
    tb = [0] + [e[0] for e in ev] + [t_end]
    T_, X_ = [], []
    x = x0
    for a, b in zip(tb[:-1], tb[1:]):
        te = np.linspace(a, b, max(2, int(npts*(b-a)/t_end)))
        sol = solve_ivp(f, (a, b), x, t_eval=te, method='LSODA', rtol=1e-8, atol=1e-10, max_step=Ts/5)
        T_.append(sol.t); X_.append(sol.y); x = sol.y[:, -1]
    t = np.concatenate(T_); X = np.concatenate(X_, axis=1)
    Vg, Rl = np.vectorize(lambda tt: pars(tt)[1])(t), None
    Rls = np.array([pars(tt)[1] for tt in t])
    v = (Rls*Ro*X[0] + Rls*X[1])/(Rls+Ro)
    return dict(t=t, v=v, iL=X[0], vc=Vref - X[4])
