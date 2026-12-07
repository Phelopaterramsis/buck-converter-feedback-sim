"""Loop-gain measurement on the switching model by voltage injection (Erickson Sec. 9.6).
vz is injected in series between the buffered sensor output (Z1 = 0) and the compensator input,
so Tv = T exactly (Z1/Z2 = 0).  T = -Vy/Vx at f_inj (the op amp is inverting)."""
import numpy as np
from sim import *

def measure_T(c, Vg, f_inj, amp=2e-3, Rl=R, t_settle=1.0e-3, n_meas=280, nsub=100):
    # window: n_meas switching periods; f_inj must be k/(n_meas*Ts)
    Tw = n_meas*Ts
    k = max(1, int(round(f_inj*Tw))); f_inj = k/Tw
    vz = lambda t: amp*np.sin(2*pi*f_inj*t) if t > 0.2e-3 else 0.0
    r = simulate(c, [], t_settle + Tw, Vg, Rl, nsub=nsub, vz=vz)
    t = r['t']; dt = Ts/nsub
    m = t > t_settle + 1e-12
    t = t[m][:n_meas*nsub]
    vy = H*r['v'][m][:n_meas*nsub]
    vx = vy + np.array([vz(tt - dt/2) for tt in t])
    e = np.exp(-2j*pi*f_inj*t)
    Vy = np.sum(vy*e); Vx = np.sum(vx*e)
    return f_inj, -Vy/Vx

if __name__ == "__main__":
    from design import design, Gc_pid
    import sys
    for fc in (28e3, 42e3):
        d = design(fc, 50, fp2=fs/2)
        c = components_from_pid(d['Gcm'], d['fL'], d['fz'], d['fp1'], d['fp2'])
        for Vg in (36, 60):
            for fi in (fc*0.5, fc, fc*1.5):
                f1, Tm = measure_T(c, Vg, fi)
                s = 2j*pi*f1
                Ta = Tu(s, Vg)*Gc_from_components(s, c)
                print(f"fc*={fc/1e3:.0f}k Vg={Vg} f={f1/1e3:.2f}k  switching |T|={20*np.log10(abs(Tm)):.2f} dB ang={np.degrees(np.angle(Tm)):.1f}  | averaged |T|={20*np.log10(abs(Ta)):.2f} dB ang={np.degrees(np.angle(Ta)):.1f}")
