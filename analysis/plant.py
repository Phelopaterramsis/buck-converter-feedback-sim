"""Buck converter plant: steady state and small-signal transfer functions (with capacitor ESR)."""
import numpy as np
pi = np.pi
# ---- nominal specifications ----
Vg_nom = 36.0; V = 12.0; L = 100e-6; Ro = 20e-3; C = 47e-6; R = 3.0
VM = 1.0; fs = 140e3; Ts = 1/fs; Vref = 5.0
H = Vref / V

def steady(Vg, Rload=R):
    D = V / Vg
    I = V / Rload
    Ig = D * I
    diL = (Vg - V) * D * Ts / (2 * L)          # peak inductor ripple
    dvC = (2 * diL) * Ts / (8 * C)              # p-p ripple from C
    dvESR = 2 * diL * Ro                         # p-p ripple from ESR
    return dict(D=D, I=I, IL=I, Ig=Ig, P=V * I, diL=diL, dvC=dvC, dvESR=dvESR, Vc=D * VM,
                ILmax=I + diL, ILmin=I - diL)

def params(Vg, Rload=R):
    D = V / Vg
    w0 = 1 / np.sqrt(L * C * (1 + Ro / Rload))
    Q = 1 / (w0 * (L / Rload + Ro * C))
    wz = 1 / (Ro * C)
    return dict(D=D, w0=w0, f0=w0 / 2 / pi, Q=Q, wz=wz, fz=wz / 2 / pi, Gd0=Vg, Gg0=D)

def den(s, Vg=Vg_nom, Rload=R):
    p = params(Vg, Rload)
    return 1 + s / (p['Q'] * p['w0']) + (s / p['w0']) ** 2

def Gvd(s, Vg=Vg_nom, Rload=R):
    p = params(Vg, Rload)
    return Vg * (1 + s / p['wz']) / den(s, Vg, Rload)

def Gvg(s, Vg=Vg_nom, Rload=R):
    p = params(Vg, Rload)
    return p['D'] * (1 + s / p['wz']) / den(s, Vg, Rload)

def Zo(s, Vg=Vg_nom, Rload=R):
    p = params(Vg, Rload)
    return s * L * (1 + s / p['wz']) / den(s, Vg, Rload)

def Tu(s, Vg=Vg_nom, Rload=R):
    """Uncompensated loop gain (Gc = 1)."""
    return H * Gvd(s, Vg, Rload) / VM

if __name__ == "__main__":
    for Vg in (36, 48, 60):
        st = steady(Vg); p = params(Vg)
        print(f"Vg={Vg}: " + ", ".join(f"{k}={v:.5g}" for k, v in st.items()))
    p = params(Vg_nom)
    print({k: f"{v:.6g}" for k, v in p.items()})
    print("H", H, "Tu0", H * Vg_nom / VM, 20 * np.log10(H * Vg_nom / VM))
    print("R0=sqrt(L/C)", np.sqrt(L / C), "Q dB", 20 * np.log10(p['Q']), "Gd0 dB", 20 * np.log10(36), "Gg0 dB", 20 * np.log10(1 / 3))
    print("1/(Q w0) check L/R+RoC", L / R + Ro * C)
    print("Zo peak approx Q*R0", p['Q'] * np.sqrt(L / C))
    # exact Zo peak
    f = np.logspace(1, 6, 200001); s = 2j * pi * f
    z = abs(Zo(s)); i = np.argmax(z); print("Zo max", z[i], "at", f[i])
    g = abs(Gvd(s)); i = np.argmax(g); print("Gvd max", 20 * np.log10(g[i]), "at", f[i])
