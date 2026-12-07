"""Final design: fc = fs/4 = 35 kHz, PM = 55 deg (averaged model, nominal Vg = 36 V)."""
import numpy as np
from plant import *
from design import design, loop_metrics, Gc_pid
from sim import components_from_pid, Gc_from_components

FC, PM, FP2 = 35e3, 55.0, fs
D_ = design(FC, PM, fp2=FP2)
C_ideal = components_from_pid(D_['Gcm'], D_['fL'], D_['fz'], D_['fp1'], D_['fp2'], R1=10e3)
# standard values (E96 1% resistors, E24 C0G capacitors)
C_std = dict(R1=10e3, R2=40.2e3, R3=698.0, C1=1.1e-9, C2=27e-12, C3=1.6e-9)

def realized_pid(c):
    R1, R2, R3, C1, C2, C3 = (c[k] for k in ('R1', 'R2', 'R3', 'C1', 'C2', 'C3'))
    Cs = C1*C2/(C1+C2)
    return dict(Gcm=R2*C1/(R1*(C1+C2)), fL=1/(2*pi*R2*C1), fz=1/(2*pi*(R1+R3)*C3),
                fp1=1/(2*pi*R3*C3), fp2=1/(2*pi*R2*Cs))

def loop_T(s, c, Vg=Vg_nom, Rload=R, gbw=None):
    G = Gc_from_components(s, c)
    if gbw:   # single-pole op amp A(s) = wt/s (inverting stage: Gc' = Gc / (1 + (1+Gc)/A))
        A = 2*pi*gbw/s
        G = G/(1 + (1 + G)/A)
    return Tu(s, Vg, Rload)*G

def xover(c, Vg=Vg_nom, Rload=R, gbw=None):
    f = np.logspace(2, np.log10(0.49*fs), 300001); s = 2j*pi*f
    T = loop_T(s, c, Vg, Rload, gbw); m = abs(T)
    i = np.where(np.diff(np.sign(m-1)))[0][-1]
    return f[i], 180 + np.degrees(np.angle(T[i]))

if __name__ == "__main__":
    print("design:", {k: round(v, 4) if isinstance(v, float) else v for k, v in D_.items()})
    print("ideal comps:", {k: f"{v:.4g}" for k, v in C_ideal.items()})
    for name, c in (("ideal", C_ideal), ("standard", C_std)):
        p = realized_pid(c)
        print(name, {k: f"{v:.5g}" for k, v in p.items()}, "Gcm dB", 20*np.log10(p['Gcm']))
        for Vg in (36, 48, 60):
            print(f"   Vg={Vg}: fc,PM = {xover(c, Vg)}  | GBW 20MHz: {xover(c, Vg, gbw=20e6)} | GBW 10MHz: {xover(c, Vg, gbw=10e6)}")
    s = 2j*pi*np.array([120, 1e3, 35e3, fs]); print("|Gc| std at 120,1k,35k,fs:", abs(Gc_from_components(s, C_std)), 20*np.log10(abs(Gc_from_components(s, C_std))))
    print("|T| std at 120 Hz:", 20*np.log10(abs(loop_T(2j*pi*120, C_std))))
