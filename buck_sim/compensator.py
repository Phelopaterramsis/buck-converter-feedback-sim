"""PID compensator: design procedure and Type-III op-amp realization.

PID form (Erickson Sec. 9.5.3):

    Gc(s) = Gcm (1 + wL/s)(1 + s/wz) / ((1 + s/wp1)(1 + s/wp2))

Type-III error amplifier (inverting, Vref on the + input):
    Zi = R1 || (R3 + 1/sC3),   Zf = (R2 + 1/sC1) || 1/sC2,   Gc = Zf / Zi
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .model import Converter, PI

E24 = [1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4, 2.7, 3.0, 3.3, 3.6, 3.9, 4.3, 4.7,
       5.1, 5.6, 6.2, 6.8, 7.5, 8.2, 9.1]
E96 = [v / 100 for v in (
    100, 102, 105, 107, 110, 113, 115, 118, 121, 124, 127, 130, 133, 137, 140, 143, 147, 150,
    154, 158, 162, 165, 169, 174, 178, 182, 187, 191, 196, 200, 205, 210, 215, 221, 226, 232,
    237, 243, 249, 255, 261, 267, 274, 280, 287, 294, 301, 309, 316, 324, 332, 340, 348, 357,
    365, 374, 383, 392, 402, 412, 422, 432, 442, 453, 464, 475, 487, 499, 511, 523, 536, 549,
    562, 576, 590, 604, 619, 634, 649, 665, 681, 698, 715, 732, 750, 768, 787, 806, 825, 845,
    866, 887, 909, 931, 953, 976)]


def nearest_standard(x: float, series: list[float]) -> float:
    if x <= 0:
        return x
    exp = np.floor(np.log10(x))
    m = x / 10 ** exp
    cands = [v for v in series] + [10.0]
    best = min(cands, key=lambda v: abs(np.log(v / m)))
    return best * 10 ** exp


@dataclass(frozen=True)
class TypeIII:
    R1: float
    R2: float
    R3: float
    C1: float
    C2: float
    C3: float

    def Gc(self, s, gbw_hz: float | None = None):
        """Compensator Zf/Zi; optional single-pole op amp A(s) = 2*pi*GBW/s."""
        Cs = self.C1 * self.C2 / (self.C1 + self.C2)
        Zf = (1 + s * self.R2 * self.C1) / (s * (self.C1 + self.C2) * (1 + s * self.R2 * Cs))
        Zi = self.R1 * (1 + s * self.R3 * self.C3) / (1 + s * (self.R1 + self.R3) * self.C3)
        G = Zf / Zi
        if gbw_hz:
            A = 2 * PI * gbw_hz / s
            G = G / (1 + (1 + G) / A)
        return G

    def pid(self) -> dict:
        Cs = self.C1 * self.C2 / (self.C1 + self.C2)
        return dict(
            Gcm=self.R2 * self.C1 / (self.R1 * (self.C1 + self.C2)),
            fL=1 / (2 * PI * self.R2 * self.C1),
            fz=1 / (2 * PI * (self.R1 + self.R3) * self.C3),
            fp1=1 / (2 * PI * self.R3 * self.C3),
            fp2=1 / (2 * PI * self.R2 * Cs),
        )

    def rounded(self) -> "TypeIII":
        """Resistors to E96 (1 %), capacitors to E24."""
        return TypeIII(
            R1=nearest_standard(self.R1, E96), R2=nearest_standard(self.R2, E96),
            R3=nearest_standard(self.R3, E96), C1=nearest_standard(self.C1, E24),
            C2=nearest_standard(self.C2, E24), C3=nearest_standard(self.C3, E24),
        )

    def as_dict(self) -> dict:
        return asdict(self)


# Component values selected in the project report (Step 6)
REPORT_DESIGN = TypeIII(R1=10.0e3, R2=40.2e3, R3=698.0, C1=1.1e-9, C2=27e-12, C3=1.6e-9)


def Gc_pid(s, Gcm, fL, fz, fp1, fp2):
    return Gcm * (1 + 2 * PI * fL / s) * (1 + s / (2 * PI * fz)) / (
        (1 + s / (2 * PI * fp1)) * (1 + s / (2 * PI * fp2)))


def design_pid(conv: Converter, fc: float, pm: float, fL_ratio: float = 10.0,
               fp2: float | None = None) -> dict:
    """Lead + PI + high-frequency-pole design for crossover fc (Hz) and phase margin pm (deg).

    Returns the PID parameters and the intermediate quantities of the procedure.
    Raises ValueError if the required lead phase is not achievable (theta <= 0 or >= 90 deg).
    """
    fp2 = conv.fs if fp2 is None else fp2
    s = 2j * PI * fc
    Tu = conv.Tu(s)
    ang_u = np.degrees(np.angle(Tu))
    fL = fc / fL_ratio
    theta = pm - 180 - ang_u + np.degrees(np.arctan(fL / fc)) + np.degrees(np.arctan(fc / fp2))
    if not (0 < theta < 89):
        raise ValueError(f"Required lead phase theta = {theta:.1f} deg is not realizable "
                         f"(needs 0 < theta < 90 deg). Lower the phase margin or the crossover.")
    th = np.radians(theta)
    fz = fc * np.sqrt((1 - np.sin(th)) / (1 + np.sin(th)))
    fp1 = fc * np.sqrt((1 + np.sin(th)) / (1 - np.sin(th)))
    g1 = Gc_pid(s, 1.0, fL, fz, fp1, fp2)
    Gcm = 1 / abs(Tu * g1)
    return dict(Gcm=Gcm, fL=fL, fz=fz, fp1=fp1, fp2=fp2, theta=theta, ang_Tu=ang_u,
                mag_Tu=abs(Tu))


def components_from_pid(pid: dict, R1: float = 10e3) -> TypeIII:
    """Exact Type-III component values for a PID (choose R1)."""
    wL, wz, wp1, wp2 = (2 * PI * pid[k] for k in ("fL", "fz", "fp1", "fp2"))
    if wp1 <= wz:
        raise ValueError("fp1 must be above fz.")
    if wp2 <= wL:
        raise ValueError("fp2 must be above fL.")
    R3 = R1 / (wp1 / wz - 1)
    C3 = 1 / (wp1 * R3)
    k = 1 - wL / wp2
    R2 = pid["Gcm"] * R1 / k
    C1 = 1 / (wL * R2)
    C2 = C1 * (1 - k) / k
    return TypeIII(R1=R1, R2=R2, R3=R3, C1=C1, C2=C2, C3=C3)
