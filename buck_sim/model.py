"""Buck converter power stage: steady state and small-signal transfer functions.

All transfer functions accept a complex frequency array ``s = j*2*pi*f`` and
include the capacitor ESR ``Ro`` (Erickson & Maksimovic, Ch. 7-8).
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

PI = np.pi


@dataclass(frozen=True)
class Converter:
    """Buck converter with voltage-mode PWM control.

    Defaults are the Power Electronics I project specifications.
    """
    Vg: float = 36.0        # input voltage (V)
    V: float = 12.0         # desired output voltage (V)
    L: float = 100e-6       # inductance (H)
    C: float = 47e-6        # output capacitance (F)
    Ro: float = 20e-3       # capacitor ESR (ohm)
    R: float = 3.0          # load resistance (ohm)
    fs: float = 140e3       # switching frequency (Hz)
    VM: float = 1.0         # PWM sawtooth amplitude (V)
    Vref: float = 5.0       # reference voltage (V)

    # ------------------------------------------------------------------ basics
    @property
    def Ts(self) -> float:
        return 1.0 / self.fs

    @property
    def H(self) -> float:
        """Sensor gain chosen so that H*V = Vref."""
        return self.Vref / self.V

    @property
    def D(self) -> float:
        return self.V / self.Vg

    def with_(self, **kw) -> "Converter":
        return replace(self, **kw)

    def validate(self) -> list[str]:
        """Return a list of problems with the parameter set (empty if fine)."""
        msgs = []
        if self.Vg <= self.V:
            msgs.append(f"A buck converter needs Vg > V (Vg = {self.Vg:g} V, V = {self.V:g} V).")
        for name in ("L", "C", "R", "fs", "VM", "Vref", "V"):
            if getattr(self, name) <= 0:
                msgs.append(f"{name} must be positive.")
        if self.Ro < 0:
            msgs.append("Ro must be zero or positive.")
        return msgs

    # ------------------------------------------------------------ steady state
    def steady_state(self, R: float | None = None, Vg: float | None = None) -> dict:
        R = self.R if R is None else R
        Vg = self.Vg if Vg is None else Vg
        D = self.V / Vg
        I = self.V / R
        diL = (Vg - self.V) * D * self.Ts / (2 * self.L)            # peak ripple
        K = 2 * self.L / (R * self.Ts)
        Kcrit = 1 - D
        return dict(
            D=D, I=I, IL=I, Ig=D * I, P=self.V * I, diL=diL,
            iL_max=I + diL, iL_min=I - diL,
            dv_C_pp=2 * diL * self.Ts / (8 * self.C),
            dv_ESR_pp=2 * diL * self.Ro,
            Vc=D * self.VM, K=K, Kcrit=Kcrit, ccm=K > Kcrit,
        )

    # --------------------------------------------------------- small signal
    def params(self, Vg: float | None = None, R: float | None = None) -> dict:
        Vg = self.Vg if Vg is None else Vg
        R = self.R if R is None else R
        w0 = 1 / np.sqrt(self.L * self.C * (1 + self.Ro / R))
        Q = 1 / (w0 * (self.L / R + self.Ro * self.C))
        wz = 1 / (self.Ro * self.C) if self.Ro > 0 else np.inf
        return dict(D=self.V / Vg, w0=w0, f0=w0 / (2 * PI), Q=Q, wz=wz, fz=wz / (2 * PI),
                    Gd0=Vg, Gg0=self.V / Vg, R0=np.sqrt(self.L / self.C))

    def _den(self, s, Vg=None, R=None):
        p = self.params(Vg, R)
        return 1 + s / (p["Q"] * p["w0"]) + (s / p["w0"]) ** 2

    def _esr(self, s, Vg=None, R=None):
        p = self.params(Vg, R)
        return 1 + s / p["wz"] if np.isfinite(p["wz"]) else np.ones_like(s)

    def Gvd(self, s, Vg=None, R=None):
        """Control-to-output transfer function v/d."""
        Vg = self.Vg if Vg is None else Vg
        return Vg * self._esr(s, Vg, R) / self._den(s, Vg, R)

    def Gvg(self, s, Vg=None, R=None):
        """Line-to-output transfer function v/vg."""
        Vg = self.Vg if Vg is None else Vg
        return (self.V / Vg) * self._esr(s, Vg, R) / self._den(s, Vg, R)

    def Zo(self, s, Vg=None, R=None):
        """Open-loop output impedance (ohm)."""
        return s * self.L * self._esr(s, Vg, R) / self._den(s, Vg, R)

    def Tu(self, s, Vg=None, R=None):
        """Uncompensated loop gain H * Gvd / VM (Gc = 1)."""
        return self.H * self.Gvd(s, Vg, R) / self.VM


def margins(f: np.ndarray, T: np.ndarray) -> dict:
    """Crossover frequency, phase margin and gain margin of a loop gain T(j2pi f).

    Uses the last 0 dB crossing (phase-margin test: single crossover, no RHP poles in T).
    """
    mag = np.abs(T)
    ph = np.degrees(np.unwrap(np.angle(T)))
    out = dict(fc=np.nan, pm=np.nan, f180=np.nan, gm_db=np.inf, n_crossings=0)
    idx = np.where(np.diff(np.sign(mag - 1)) != 0)[0]
    out["n_crossings"] = int(len(idx))
    if len(idx):
        i = idx[-1]
        # log interpolation between i and i+1
        l1, l2 = np.log10(f[i]), np.log10(f[i + 1])
        m1, m2 = np.log10(mag[i]), np.log10(mag[i + 1])
        a = (0 - m1) / (m2 - m1)
        out["fc"] = 10 ** (l1 + a * (l2 - l1))
        out["pm"] = 180 + (ph[i] + a * (ph[i + 1] - ph[i]))
        # keep PM in (-180, 180]
        out["pm"] = (out["pm"] + 180) % 360 - 180
    # Phase crossovers (angle T = -180 deg). Only those with |T| < 1 define a gain margin;
    # a -180 deg crossing with |T| > 1 means the loop is conditionally stable
    # (the Nyquist plot crosses the negative real axis to the left of -1 and comes back).
    out["conditional"] = False
    out["f180_cond"] = np.nan
    out["mag180_cond_db"] = np.nan
    jdx = np.where(np.diff(np.sign(ph + 180)) != 0)[0]
    for j in jdx:
        if mag[j] < 1:
            gm = -20 * np.log10(mag[j])
            if gm < out["gm_db"]:
                out["gm_db"], out["f180"] = gm, f[j]
        elif not out["conditional"]:
            out["conditional"] = True
            out["f180_cond"] = f[j]
            out["mag180_cond_db"] = 20 * np.log10(mag[j])
    return out


def freq_axis(fmin=10.0, fmax=1e6, n=2000) -> np.ndarray:
    return np.logspace(np.log10(fmin), np.log10(fmax), n)
