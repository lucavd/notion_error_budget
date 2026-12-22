# Reference outputs from numpy/scipy for the R signal helpers (R/utils_signal.R).
# Uses the same functions as reference/exploratory_python/03_rules.py.
import numpy as np, pandas as pd, itertools, json
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
FS = 5.0
d = pd.read_csv('verify/signal_check_input.csv')
def hoover(t, roll, T1, T2, T3, T4, sig, sgn):
    rv = np.gradient(gaussian_filter1d(roll, sig) if sig > 0 else roll) * FS * sgn
    ev = []; started = False; last = -1e9
    for i in range(len(t)):
        if not started and rv[i] > T1 and t[i] - last > T4: started = True; ts = t[i]
        elif started and rv[i] < -T2 and t[i] - ts > T3: ev.append(0.5 * (ts + t[i])); started = False; last = t[i]
    return ev
def pitchpk(t, x, P, D, sig):
    x = gaussian_filter1d(x, sig) if sig > 0 else x
    pk, _ = find_peaks(x, prominence=P, distance=max(1, int(D * FS)))
    return list(t[pk])
H = [dict(T1=a, T2=b, T3=c, T4=e, sig=g, sgn=h) for a, b, c, e, g, h in itertools.product([5, 10, 45], [5, 20], [0.4, 2], [2, 8], [0, 1], [1, -1])]
Pp = [dict(P=a, D=b, sig=c) for a, b, c in itertools.product([3, 8, 20, 40], [1, 2, 5, 8], [0, 1, 2])]
out = {'unwrap': {}, 'g1': {}, 'g2': {}, 'grad': {}, 'hoover': [], 'pitch': []}
for sid, g in d.groupby('seg_id'):
    t = g.t.values; roll = g.roll.values; pitch = g.pitch.values
    out['unwrap'][int(sid)] = list(np.degrees(np.unwrap(np.radians(g.roll_raw.values))))
    out['g1'][int(sid)] = list(gaussian_filter1d(roll, 1)); out['g2'][int(sid)] = list(gaussian_filter1d(pitch, 2))
    out['grad'][int(sid)] = list(np.gradient(roll))
    for j, p in enumerate(H): out['hoover'].append(dict(seg_id=int(sid), j=j, **p, ev=hoover(t, roll, **p)))
    for j, p in enumerate(Pp): out['pitch'].append(dict(seg_id=int(sid), j=j, **p, ev=pitchpk(t, pitch, **p)))
json.dump(out, open('verify/signal_check_scipy.json', 'w'))
print('hoover cases', len(out['hoover']), 'pitch cases', len(out['pitch']))
