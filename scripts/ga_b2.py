#!/usr/bin/env python3
# ga_b2.py : SilenitB B2 - karsi-olgusal Bi24Ga2O39 konfigurasyonlarini KENDI hacminde relaks (hakem: Fe hacminde P = -0.76..-1.06 GPa).
# a0(Bi24Ga2O39, 2A) = 10.3281 A (ga_f2cb_oku.log, 90/360 P(V) sifiri). Site enerjileriyle tutarlilik icin 80/320 (bu hacimde 80 Ry
# Pulay ofseti ~ -0.3 GPa beklenir). Baslangic: en dusuk relakse geometri (kesirli koordinatlar ayni). Konfig: 2A (ga2A_rel), 2C (en dusuk:
# ga2C_rel/b3_2C_*), 2D2 (ga2D2_rel). Kullanim: python3 99_analiz/ga_b2.py uret | oku ; is: sbatch -t 24:00:00 -J b2_2A job_site.sh b2_2A
# ONCEDEN YAZILAN OLCUTLER (05.12.2026, sonuc gorulmeden):
#  K14 3/3 JD + bfgs.
#  K15 tutarlilik: dogrudan E(kendi hacim) - E(Fe hacmi) ile iki hacmin QE basinclarindan yamuk tahmini -1/2 (P_F + P_0)(V_0 - V_F)
#      farki <= 10 meV/konfig olmali (80 Ry Pulay ofseti iki hacimde ayni oldugu icin buyuk olcude sadelesir); asarsa incelenir.
#  K16 dE(2C - 2A) kendi hacminde: |dE| <= 0.10 eV -> 'tetrahedral tercih yok' ifadesi kalir (sayi guncellenir); dE > +0.10 eV -> karsi-
#      olgusalda tetrahedral tercih geri gelir -> ana iddia DUR; dE < -0.10 eV -> karsi-olgusal bolunmus konfigurasyonu secer (ifade degisir).
#      dE(2D2 - 2A) raporlanir.
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_elek as ge
B, RY, B2A, GPA = g.B, 13.605693, 0.529177210903, 160.21766208
ADAY = {'2A': ['ga2A_rel'], '2C': ['ga2C_rel', 'b3_2C_s1', 'b3_2C_s2'], '2D2': ['ga2D2_rel']}

def a0():
    m = re.search(r'Bi24Ga2O39 \(2A\): V0 [\d.]+ A3, a0 ([\d.]+) A', open(B + '/99_analiz/ga_f2cb_oku.log').read())
    if not m: g.dur('ga_f2cb_oku.log: a0 bulunamadi')
    return float(m.group(1))

def kaynak(k):
    R = [(g.oku1('%s/03_site/%s/run.out' % (B, d)), d) for d in ADAY[k]]
    R = [(r, d) for r, d in R if r and r['jd'] and r['bf']]
    if not R: g.dur(k + ': yakinsamis kaynak yok')
    r, d = min(R, key=lambda x: x[0]['E']); return r, d

def uret():
    J = open(B + '/job_site.sh').read()
    if 'temizlik' not in J or 'wfc*.dat' in J: g.dur('job_site.sh temizliksiz ya da eski desen')
    a = a0(); cd = a / B2A
    for k in ADAY:
        r, d = kaynak(k); X = g2.konum(r['t'])
        n = {e: sum(1 for x, _ in X if x == e) for e in ('Bi', 'Ga', 'O')}
        if n != {'Bi': 24, 'Ga': 2, 'O': 39}: g.dur('%s sayim %s' % (d, n))
        T = open('%s/03_site/%s/run.in' % (B, d)).read()
        t = g.setk(g.setk(ge.konum_koy(T, X), 'prefix', "'b2_%s'" % k), 'celldm(1)', '%.8f' % cd)
        if '%.8f' % cd not in t: g.dur('celldm yazilamadi')
        g.yaz('%s/03_site/b2_%s' % (B, k), t)
        print('b2_%s: kaynak %s (E %.8f Ry, P %+.2f kbar) | a = %.4f A, celldm %.8f | yazildi' % (k, d, r['E'], r['P'], a, cd))

def oku():
    a = a0(); V = a ** 3; aF = 19.58225862 * B2A; VF = aF ** 3; E = {}
    for k in ADAY:
        r0, d = kaynak(k); r = g.oku1('%s/03_site/b2_%s/run.out' % (B, k))
        if r is None: print('b2_%s YOK' % k); continue
        est = -0.5 * (r0['P'] + r['P']) / 10 * (V - VF) / GPA * 1000      # meV; P GPa, V A^3 (yamuk)
        print('b2_%s: JD %d bfgs %d adim %d P %+.2f kbar | E %.8f Ry | E(kendi hacim) - E(Fe hacmi) %+.1f meV | yamuk tahmini %+.1f meV | %s' % (
            k, r['jd'], r['bf'], r['ns'], r['P'], r['E'], (r['E'] - r0['E']) * RY * 1000, est, r['w']))
        if r['jd'] and r['bf']: E[k] = (r['E'], (r['E'] - r0['E']) * RY * 1000, est)
    if len(E) < 3: print('### K14: 3/3 gerekir; karar yok'); return
    k15 = max(abs(v[1] - v[2]) for v in E.values())
    print('K15 maks |dogrudan - tahmin| = %.1f meV -> %s' % (k15, 'tutarli' if k15 <= 10 else 'TUTARSIZ -> incele'))
    dC = (E['2C'][0] - E['2A'][0]) * RY; dD = (E['2D2'][0] - E['2A'][0]) * RY
    print('K16 dE(2C - 2A) = %+.4f eV (Fe hacminde +0.0105) | dE(2D2 - 2A) = %+.4f eV (Fe hacminde +0.1838) -> %s' % (dC, dD,
          'tetrahedral tercih yok (ifade kalir)' if abs(dC) <= 0.10 else ('DUR: tetrahedral tercih geri geliyor' if dC > 0 else 'karsi-olgusal bolunmus konfigurasyonu SECER')))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b2.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
