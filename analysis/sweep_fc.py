import numpy as np, json
from design import design
from sim import *
from measure_T import measure_T

def measured_crossover(c, Vg, f_lo, f_hi, Rl=R):
    # bisection on log f for |T| = 1 using the switching model
    res = {}
    def g(f):
        f1, Tm = measure_T(c, Vg, f, Rl=Rl)
        res[f1] = Tm
        return f1, abs(Tm)
    a, b = f_lo, f_hi
    fa, ma = g(a); fb, mb = g(b)
    if not (ma > 1 > mb):
        return None
    for _ in range(7):
        m = np.sqrt(a*b); fm, mm = g(m)
        if mm > 1: a = m
        else: b = m
    # interpolate in log domain between the last bracket points
    fa, Ta = min(res.items(), key=lambda kv: abs(kv[0]-a)); fb, Tb = min(res.items(), key=lambda kv: abs(kv[0]-b))
    la, lb = np.log(fa), np.log(fb); ma, mb = np.log(abs(Ta)), np.log(abs(Tb))
    lc = la + (0-ma)*(lb-la)/(mb-ma)
    ph = np.degrees(np.angle(Ta)) + (np.degrees(np.angle(Tb))-np.degrees(np.angle(Ta)))*(lc-la)/(lb-la)
    return np.exp(lc), 180 + ph

