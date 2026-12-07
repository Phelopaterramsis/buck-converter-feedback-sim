"""Max-fc study for the final design family (PM* = 55 deg at 36 V, fL = fc/10, fp2 = fs)."""
import numpy as np, json
from design import design, Gc_pid
from sim import components_from_pid, simulate
from sweep_fc import measured_crossover
from plant import *
rows = []
for fc in (20e3, 25e3, 30e3, 35e3, 40e3, 45e3, 50e3):
    d = design(fc, 55, fp2=fs)
    c = components_from_pid(d['Gcm'], d['fL'], d['fz'], d['fp1'], d['fp2'])
    m36 = measured_crossover(c, 36, 0.5*fc, 0.49*fs)
    m60 = measured_crossover(c, 60, 0.5*fc, 0.49*fs)
    r = simulate(c, [], 1.2e-3, 36, R); vcpp = np.ptp(r['vc'][-3000:])
    Gfs = abs(Gc_pid(2j*pi*fs, d['Gcm'], d['fL'], d['fz'], d['fp1'], d['fp2']))
    row = dict(fc=fc, theta=d['theta'], ratio=d['fp1']/d['fz'], Gfs_dB=20*np.log10(Gfs), vcpp=vcpp,
               fc36=m36[0], pm36=m36[1], fc60=m60[0], pm60=m60[1])
    rows.append(row)
    print(f"fc*={fc/1e3:.0f}k theta={d['theta']:.1f} fp1/fz={row['ratio']:.1f} |Gc(fs)|={row['Gfs_dB']:.1f}dB vc_pp={vcpp*1e3:.0f}mV | 36V: {m36[0]/1e3:.1f}k {m36[1]:.1f}deg | 60V: {m60[0]/1e3:.1f}k ({m60[0]/fs:.2f} fs) {m60[1]:.1f}deg", flush=True)
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "report", "latex", "figs") + os.sep
json.dump(rows, open(OUT + 'sweep_final.json', 'w'), indent=1, default=float)
