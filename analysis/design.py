"""PID (lead + PI + HF pole) design for the buck voltage loop."""
import numpy as np
from plant import *

def Gc_pid(s, Gcm, fL, fz, fp1, fp2):
    return Gcm * (1 + 2*pi*fL/s) * (1 + s/(2*pi*fz)) / ((1 + s/(2*pi*fp1)) * (1 + s/(2*pi*fp2)))

def design(fc, pm, fL_ratio=10, fp2=None):
    s = 2j*pi*fc
    fL = fc/fL_ratio
    ang_u = np.degrees(np.angle(Tu(s)))
    extra = np.degrees(np.arctan(fL/fc)) + (np.degrees(np.arctan(fc/fp2)) if fp2 else 0)
    theta = pm - 180 - ang_u + extra
    th = np.radians(theta)
    fz = fc*np.sqrt((1-np.sin(th))/(1+np.sin(th))); fp1 = fc*np.sqrt((1+np.sin(th))/(1-np.sin(th)))
    G1 = Gc_pid(s, 1.0, fL, fz, fp1, fp2 if fp2 else 1e30)
    Gcm = 1/abs(Tu(s)*G1)
    return dict(fc=fc, pm=pm, theta=theta, ang_u=ang_u, fL=fL, fz=fz, fp1=fp1, fp2=fp2 if fp2 else 1e30, Gcm=Gcm)

def loop_metrics(d, Vg=Vg_nom, Rload=R, f=None):
    if f is None: f = np.logspace(1, np.log10(fs/2), 400001)
    s = 2j*pi*f
    T = Tu(s, Vg, Rload)*Gc_pid(s, d['Gcm'], d['fL'], d['fz'], d['fp1'], d['fp2'])
    m = abs(T)
    idx = np.where(np.diff(np.sign(m-1)))[0]
    out = []
    for i in idx:
        ph = np.degrees(np.angle(T[i]))
        out.append((f[i], 180+ph if ph < 0 else ph-180))
    return out

if __name__ == "__main__":
    for fp2_mode in ("fs/2", "fs"):
        print("==== fp2 =", fp2_mode)
        for fc in (14e3, 20e3, 25e3, 28e3, 35e3):
            for pm in (45, 50, 55):
                fp2 = fs/2 if fp2_mode == "fs/2" else fs
                d = design(fc, pm, fp2=fp2)
                res = {Vg: loop_metrics(d, Vg) for Vg in (36, 48, 60)}
                Ghf = d['Gcm']*(d['fp1']/d['fz'])  # gain between fp1 and fp2 (approx)
                s_fs = 2j*pi*fs
                Gfs = abs(Gc_pid(s_fs, d['Gcm'], d['fL'], d['fz'], d['fp1'], d['fp2']))
                print(f"fc={fc/1e3:.0f}k PM*={pm} th={d['theta']:.1f} fz={d['fz']:.0f} fp1={d['fp1']:.0f} Gcm={d['Gcm']:.3f} "
                      f"|Gc(fs)|={Gfs:.2f} " + " | ".join(f"{Vg}V: " + ",".join(f"fc={a/1e3:.1f}k pm={b:.1f}" for a, b in r) for Vg, r in res.items()))
