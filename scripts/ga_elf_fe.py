#!/usr/bin/env python3
# ga_elf_fe.py: Fe makalesinin (JSSC-26-2217, Sec. 2.5) ELF radyal profil yontemi, Ga konfigurasyonlarina AYNEN (post hoc).
# Bi_tet cevresi, 0.8-2.6 A, 0.05 A kabuk; bagli O (<=2.6 A) yonlerine 45 derece koni maskeli; 1.05-1.65 A en yuksek yerel
# maksimum ve belirginligi (0.9 A ile konumu arasindaki en dusuk degere gore yukseklik); maksimumun acik yonle acisi.
# Kullanim: python3 ga_elf_fe.py cikti.dat B=elf_B/elf.cube A=elf_A/elf.cube ...
import sys
import numpy as np
B2A = 0.529177
def oku(f):
    with open(f) as h:
        h.readline(); h.readline(); n = abs(int(h.readline().split()[0])); N, V, Z, R = [], [], [], []
        for _ in range(3):
            w = h.readline().split(); N.append(int(w[0])); V.append([float(x) for x in w[1:4]])
        for _ in range(n):
            w = h.readline().split(); Z.append(int(float(w[0]))); R.append([float(x) for x in w[2:5]])
        D = np.array(h.read().split(), dtype=float)
    N, V = np.array(N), np.array(V)
    assert np.abs(V - np.diag(np.diag(V))).max() < 1e-6 and D.size == N.prod()
    return np.array(Z), np.array(R) * B2A, D.reshape(N), N, np.diag(V) * B2A
def profil(f):
    Z, R, D, N, h = oku(f); a = N * h; tur = {int((Z == z).sum()): z for z in set(Z)}
    bi, O = np.where(Z == tur[25])[0], np.where(Z == tur[39])[0]
    t = min(bi, key=lambda i: np.linalg.norm((R[i] / a) % 1.0 - 0.5))
    c, m = R[t] / h, np.ceil(2.7 / h).astype(int)
    ix = [np.arange(int(round(c[i])) - m[i], int(round(c[i])) + m[i] + 1) for i in range(3)]
    sub = D[np.ix_(*[ix[i] % N[i] for i in range(3)])]
    g = np.stack(np.meshgrid(*[ix[i] * h[i] - R[t][i] for i in range(3)], indexing='ij'), -1); r = np.linalg.norm(g, axis=-1)
    dO = R[O] - R[t]; dO -= np.round(dO / a) * a; b = dO[np.linalg.norm(dO, axis=1) <= 2.6]; ok = np.ones(r.shape, bool)
    for v in b: ok &= (g @ (v / np.linalg.norm(v))) < np.cos(np.radians(45)) * r
    acik = -(b / np.linalg.norm(b, axis=1)[:, None]).sum(0); lo = np.arange(0.8, 2.6 - 1e-9, 0.05); y, p = [], []
    for x in lo:
        w = ok & (r >= x) & (r < x + 0.05); q = np.where(w, sub, -1.0); k = np.unravel_index(np.argmax(q), q.shape)
        y.append(q[k] if w.any() else np.nan); p.append(g[k])
    return lo + 0.025, np.array(y), np.array(p), acik, len(b), sorted(np.linalg.norm(b, axis=1))
out, Y, ad = sys.argv[1], [], []
for s in sys.argv[2:]:
    n, f = s.split('=', 1); x, y, p, acik, nb, db = profil(f)
    ic = [i for i in range(1, len(x) - 1) if 1.05 <= x[i] <= 1.65 and y[i] > y[i - 1] and y[i] >= y[i + 1]]
    if ic:
        k = max(ic, key=lambda i: y[i]); pr = y[k] - np.nanmin(y[(x >= 0.9) & (x <= x[k])])
        ang = np.degrees(np.arccos(p[k] @ acik / np.linalg.norm(p[k]) / np.linalg.norm(acik))) if np.linalg.norm(acik) > 1e-3 else np.nan
        print('%-3s bagli O %d (%s A) | maks %.2f @ %.3f A, belirginlik %.3f, acik yonle aci %.1f' % (n, nb, ' '.join('%.3f' % d for d in db), y[k], x[k], pr, ang))
    else:
        print('%-3s bagli O %d (%s A) | 1.05-1.65 A arasinda yerel maksimum YOK' % (n, nb, ' '.join('%.3f' % d for d in db)))
    Y.append(y); ad.append(n)
np.savetxt(out, np.c_[x, np.array(Y).T], fmt='%.4f', header='r_A ' + ' '.join(ad)); print('yazildi', out)
