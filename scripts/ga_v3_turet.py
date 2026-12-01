# ga_v3_turet.py : SilenitB taslak v3 - AI hakem turu 1 sonrasi turetilen sayilar (0 cekirdek-saat).
# Girdi yalniz depo data/ dosyalari + JANAF O2 tablosu [lit] + Wang-Maxisch-Ceder O2 duzeltmesi [lit].
# Cikti: data/ga_v3_turet.log.  Kullanim: python3 scripts/ga_v3_turet.py  (depo kokunden)
import re, numpy as np
D = 'data'; RYEV = 13.605693123; KB = 8.617333262e-5; KJ = 96.48533212
out = []
def p(*s): out.append(' '.join(str(x) for x in s))
def rx(f):
    L = open(f).read().split('\n'); i = L.index('PRIMCOORD'); a = float(L[i - 3].split()[0]); n = int(L[i + 1].split()[0])
    E, X = [], []
    for l in L[i + 2:i + 2 + n]:
        q = l.split(); E.append(q[0]); X.append([float(v) / a for v in q[1:4]])
    return a, E, np.array(X)
def dist(u, v, a): w = (u - v + 0.5) % 1 - 0.5; return np.linalg.norm(w) * a
T = open(D + '/ga_tablolar.txt').read()

# 1) Tablo 1: P23 O yorunge temsilcileri (relakse stokiyometrik hucre)
a, ES, XS = rx(D + '/Bi25GaO40_S.xsf')
iGa = ES.index('Ga'); cen = np.array([.5, .5, .5])
iBt = min((i for i, e in enumerate(ES) if e == 'Bi'), key=lambda i: dist(XS[i], cen, a))
O = [i for i, e in enumerate(ES) if e == 'O']
diag = [i for i in O if np.ptp(XS[i] % 1) < 1e-3]
def e4(i):  # P23 4e yorungesi: (x,x,x), (x,-x,-x), ... -> min(q, 1-q) uc bilesende esit
    m = np.minimum(XS[i] % 1, 1 - XS[i] % 1); return np.ptp(m) < 1e-3
p('== Tablo 1: O yorungeleri (Bi25GaO40_S.xsf, a = %.4f A) ==' % a)
def env(i):
    dd = sorted((dist(XS[i], XS[j], a), ES[j]) for j in range(len(ES)) if j != i and ES[j] != 'O')[:4]
    return ', '.join('%s %.3f' % (e, x) for x, e in dd)
for i in sorted(diag, key=lambda i: XS[i][0] % 1):
    x = XS[i][0] % 1
    p('diag O#%d x = %.4f | d(Ga) %.3f d(Bi_tet) %.3f | en yakin katyonlar: %s' % (i, x, dist(XS[i], XS[iGa], a), dist(XS[i], XS[iBt], a), env(i)))
for lab, ref in (('C', (0.012, 0.248, 0.366)), ("C'", (0.130, 0.490, 0.756))):
    i = min(O, key=lambda j: dist(XS[j], np.array(ref), a))
    p('%s O#%d (%.4f, %.4f, %.4f) | %s' % (lab, i, *(XS[i] % 1), env(i)))

# 2) Bos orgu sitesi: O atomlari S sitelerine optimal esleme (Hungarian); bos kalan S sitesi + en cok kayan O
from scipy.optimize import linear_sum_assignment as lsa
p('== bos orgu sitesi (optimal esleme, Bi25GaO40_S.xsf sitelerine) ==')
for f in ('Bi25GaO39_B', 'Bi25GaO39_A', 'Bi25GaO39_C', 'Bi24Ga2O39_2A', 'Bi24Ga2O39_2B', 'Bi24Ga2O39_2C'):
    _, EC, XC = rx('%s/%s.xsf' % (D, f))
    iC = [i for i, e in enumerate(EC) if e == 'O']
    M = np.array([[dist(XC[i], XS[j], a) for j in O] for i in iC]); r, c = lsa(M)
    bos = [j for j in O if j not in {O[k] for k in c}][0]
    k = int(np.argmax(M[r, c])); io, js = iC[r[k]], O[c[k]]
    tip = '4e, x=%.4f' % (XS[bos][0] % 1) if e4(bos) else '12j'
    p('%-14s bos S#%d (%.4f %.4f %.4f) [%s] | en cok kayan O: kendi sitesine (S#%d) %.3f A, bos siteye %.3f A' % (
        f, bos, *(XS[bos] % 1), tip, js, M[r[k], c[k]], dist(XC[io], XS[bos], a)))
p('d(S#30 12j C sitesi, S#57) = %.3f A' % dist(XS[30], XS[57], a))

# 3) Kimyasal potansiyel sinirlari
dHBi = float(re.search(r'dH_f Bi2O3 ([-\d.]+)', T).group(1)); dHGa = float(re.search(r'beta-Ga2O3 ([-\d.]+)', T).group(1))
dmu_old = -float(re.search(r'aralik ([\d.]+) eV', T).group(1))
p('== mu_O ==')
p('eski O-fakir (Bi + Ga metal, Eq. 2 v2): dmu_O = %.3f eV' % dmu_old)
p('Bi/Bi2O3 dengesi: dmu_O = dH_f(Bi2O3)/3 = %.3f/3 = %.3f eV' % (dHBi, dHBi / 3))
p('Ga/Ga2O3 dengesi: dmu_O = dH_f(Ga2O3)/3 = %.3f/3 = %.3f eV (daha dusuk -> Bi metali once cokelir)' % (dHGa, dHGa / 3))
p('kontrol: (Bi=0, Ga=0, dmu_O = %.3f) Bi2O3 kosulu 3*dmu_O = %.3f > dH_f(Bi2O3) %.3f -> silenit PBE konveks zarfinin ustunde; kararlilik bolgesi yok' % (dmu_old, 3 * dmu_old, dHBi))
dmu_poor = round(dHBi / 3, 3)
# O2 duzeltmesi [lit: Wang, Maxisch, Ceder PRB 73, 195107 (2006); 1.36 eV/O2]
dO = 1.36 / 2
# JANAF O2 [lit: NIST-JANAF O-029]: T, S (J/mol/K), H-H(298) (kJ/mol); H(298)-H(0) = 8.683 kJ/mol
J = {900: (239.931, 19.241), 1000: (243.578, 22.703), 1100: (246.922, 26.212), 1200: (250.010, 29.761)}
def dmuT(Tk, pO2=0.21):
    ks = sorted(J); lo = max(k for k in ks if k <= Tk); hi = min(k for k in ks if k >= Tk)
    f = 0 if hi == lo else (Tk - lo) / (hi - lo)
    S = J[lo][0] + f * (J[hi][0] - J[lo][0]); H = J[lo][1] + f * (J[hi][1] - J[lo][1]) + 8.683
    return 0.5 * (H - Tk * S / 1000) / KJ + 0.5 * KB * Tk * np.log(pO2)
p('== dmu_O(T, pO2 = 0.21 bar) (JANAF O2, dogrusal ara degerleme; O2 ZPE ihmal) ==')
TT = {'700 C (L&R tavlama)': 973.15, '770 C (Skapin)': 1043.15, '830 C (kart 42-0180 sondurme)': 1103.15}
for k, v in TT.items(): p('%s: %.3f eV' % (k, dmuT(v)))
dmin, dmax = min(dmuT(v) for v in TT.values()), max(dmuT(v) for v in TT.values())

# 4) E_form tablosu
L5 = open(D + '/ga_f5_oku.log').read()
dE = {'B': 0.0}
for m in re.finditer(r'^(B|A|C)\s+\+([\d.]+)', T, re.M): dE[m.group(1)] = float(m.group(2))
for k in ('D1', 'D2'): dE[k] = float(re.search(r'f5_%s: .*?dE\(B\) ([+-][\d.]+) eV' % k, L5).group(1))
EfB = float(re.search(r'^B\s+\+0\.0000\s+([-\d.]+)', T, re.M).group(1))
p('== E_form (eV): ham O-zengin | +O2 duzeltmesi (%.2f/O) | O-fakir (Bi/Bi2O3, %.3f) | sentez %.2f..%.2f ham / duzeltmeli ==' % (dO, dmu_poor, dmax, dmin))
for k in ('B', 'A', 'C', 'D1', 'D2'):
    r = EfB + dE[k]
    p('%-2s dE %+.3f | rich %+.3f | rich+corr %+.3f | poor %+.3f | sentez ham %+.2f..%+.2f | duzeltmeli %+.2f..%+.2f' % (
        k, dE[k], r, r + dO, r + dmu_poor, r + dmin, r + dmax, r + dO + dmin, r + dO + dmax))
hS = float(re.search(r'Bi25GaO40 \+([\d.]+) eV', T).group(1)); hB = float(re.search(r'Bi25GaO39 \+([\d.]+) eV', T).group(1))
p('hull: Bi25GaO39 +%.3f (O2 icermez) | Bi25GaO40 +%.3f ham, O2 duzeltmesiyle +%.3f eV/hucre' % (hB, hS, hS - dO))

# 5) Aralik / yuzde hesaplari
p('== aritmetik ==')
ex = (2.68, 2.95, 2.99)
for lab, g in (('PBE B', 2.210), ('HSE S', 2.040)):
    p('%s %.3f: deneyin altinda %.2f..%.2f eV' % (lab, g, ex[0] - g, ex[-1] - g))
p('HSE B 3.201: deneyin ustunde %.2f eV (2.99) / %.2f (2.95)' % (3.201 - 2.99, 3.201 - 2.95))
s = 10.183 / 10.3625
for lab, v in (('yuvarlanmis 0.312', 0.312), ('0.317 x olcek', 0.317 * s)):
    p('Bi_tet kayma sapmasi (%s): %+.2f %%' % (lab, (v / 0.3175 - 1) * 100))
p('Ga-O ort 1.905 x olcek = %.3f -> %+.2f %%' % (1.905 * s, (1.905 * s / 1.879 - 1) * 100))
F4 = open(D + '/ga_f4_ozet.log').read(); Si = open(D + '/ga_f4si_oku.log').read()
aB = float(re.search(r'sikistirma kolu 0.94-1.00\s+n=5 V0 [\d.]+ a0 ([\d.]+)', F4).group(1))
aSi = float(re.search(r'a0 ([\d.]+) A, B0', Si).group(1))
p('PBE kafes hatasi (BM3 a0): Si %.4f/10.105 -> %+.2f %% | Ga %.4f/10.183 -> %+.2f %%' % (aSi, (aSi / 10.105 - 1) * 100, aB, (aB / 10.183 - 1) * 100))
C2 = open(D + '/ga_f2c_oku.log').read() if False else T
P = [float(x) for x in re.findall(r'ga2[ABC]\s+dE [+\d.]+ eV\s+P ([-\d.]+) kbar', T)]
dP = (max(P) - min(P)) / 10
p('2A/2B/2C basinc farki %.3f GPa -> da = a dP/(3 B0) = %.4f A (a 10.3567, B0 45.6)' % (dP, 10.3567 * dP / (3 * 45.6)))
p('kBT(700 C) = %.1f meV' % (KB * 973.15 * 1000))
open(D + '/ga_v3_turet.log', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
