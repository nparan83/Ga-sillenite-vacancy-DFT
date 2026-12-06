#!/usr/bin/env python3
# ga_b6.py : SilenitB B6 - kontrol katyonu: Bi_tet -> In3+ (buyuk, yalin ciftsiz; SG15 In_ONCV_PBE-1.0, 13 e) -> Bi24GaInO39.
# Soru: tetrahedral site tercihi Bi_tet'in BOYUTU/koordinasyon esnekligiyle mi, yalin ciftiyle mi ilgili? (B5: yalniz B'de s-p karisimi.)
# Baslangic: relakse Bi25GaO39 konfigurasyonlari, Bi_tet -> In (F2c ile ayni yol): B_In (gaB_rel; bosluk In tetrahedronunda),
# A_In (gaA_rel; bosluk Ga tetrahedronunda), C_In (en dusuk b3_C_*/gaC_rel; bolunmus O(1)/O(2)). a = 10.3625 A, 80/320, k2, nspin = 1.
# Kullanim: python3 99_analiz/ga_b6.py uret | oku ; is: sbatch -t 24:00:00 -J b6_B job_site.sh b6_B (A, C)
# ONCEDEN YAZILAN OLCUTLER (06.12.2026, sonuc gorulmeden):
#  K17 3/3 JD + bfgs.
#  K18 D_In = min(E(A_In), E(C_In)) - E(B_In).  D_In >= +0.30 eV -> buyuk, yalin ciftsiz bir katyon da bosluga tetrahedronunu sectirir:
#      tercih icin yalin cift GEREKMEZ (boyut/koordinasyon yeterli) -> baslik ve 'lone pair' ifadeleri buna gore. |D_In| <= 0.10 eV ->
#      In ile tercih yok: Bi'ye ozgu (yalin cift ile tutarli; B5). 0.10 < D_In < 0.30 -> kismi; D_In < -0.10 -> bosluk In'den kacar.
#  K19 raporlanir: In'in [111] kaymasi ve In-O < 2.6 A bag sayisi (B_In'de In 3'lu mu kaliyor), Ga cevresi.
import sys, os, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_elek as ge
B, RY = g.B, 13.605693
A = 19.58225862 * 0.529177
UPF, MASS = 'In_ONCV_PBE-1.0.upf', '114.818'
KAY = {'B': ['gaB_rel'], 'A': ['gaA_rel'], 'C': ['gaC_rel', 'b3_C_s1', 'b3_C_s2']}

def kaynak(k):
    R = [(g.oku1('%s/03_site/%s/run.out' % (B, d)), d) for d in KAY[k]]
    R = [(r, d) for r, d in R if r and r['jd'] and r['bf']]
    if not R: g.dur(k + ': yakinsamis kaynak yok')
    return min(R, key=lambda x: x[0]['E'])

def uret():
    if not os.path.exists('%s/00_pseudo/%s' % (B, UPF)): g.dur('00_pseudo/%s yok' % UPF)
    zi = g.zval(UPF)
    if int(round(zi)) != 13: g.dur('In z_valence %s (13 beklenir)' % zi)
    J = open(B + '/job_site.sh').read()
    if 'temizlik' not in J or 'wfc*.dat' in J: g.dur('job_site.sh temizliksiz ya da eski desen')
    for k in KAY:
        r, d = kaynak(k); X = g2.konum(r['t'])
        if len(X) != 65: g.dur('%s: %d atom' % (d, len(X)))
        bt = g2.geo(X, A)['bt']; X = [('In' if i == bt else e, x) for i, (e, x) in enumerate(X)]
        n = {e: sum(1 for x, _ in X if x == e) for e in ('Bi', 'Ga', 'In', 'O')}
        if n != {'Bi': 24, 'Ga': 1, 'In': 1, 'O': 39}: g.dur('%s: sayim %s' % (k, n))
        T = open('%s/03_site/%s/run.in' % (B, d)).read()
        t = g.setk(g.setk(ge.konum_koy(T, X), 'prefix', "'b6_%s'" % k), 'ntyp', '4')
        t, c = re.subn(r'(?m)^(ATOMIC_SPECIES[^\n]*\n)', r'\g<1>  In  %s  %s\n' % (MASS, UPF), t)
        if c != 1: g.dur('ATOMIC_SPECIES bulunamadi')
        g.yaz('%s/03_site/b6_%s' % (B, k), t)
        print('b6_%s: kaynak %s, Bi_tet #%d -> In | Bi24 Ga In O39, N = 620 | yazildi' % (k, d, bt + 1))

def konum4(t):                                    # ga_f2.konum yalniz Bi/Ga/O tanir; In dahil
    k = t.rfind('ATOMIC_POSITIONS'); X = []
    for l in t[k:].splitlines()[1:]:
        w = l.split()
        if len(w) < 4 or w[0] not in ('Bi', 'Ga', 'In', 'O'): break
        X.append((w[0], [float(q) for q in w[1:4]]))
    return X

def incevre(X):
    i = [j for j, (e, _) in enumerate(X) if e == 'In'][0]; u = g2.fark(X[i][1], [.5] * 3)
    O = sorted(g2.boy(g2.fark(y, X[i][1]), A) for e, y in X if e == 'O')
    gi = [j for j, (e, _) in enumerate(X) if e == 'Ga'][0]; v = g2.fark(X[gi][1], [0.] * 3)
    Og = sorted(g2.boy(g2.fark(y, X[gi][1]), A) for e, y in X if e == 'O')
    return 'In [111] %+.3f A, In-O < 2.6: %d (%s) | Ga [111] %+.3f A, Ga-O < 2.3: %d' % (
        A * sum(u) / math.sqrt(3), sum(1 for o in O if o < 2.6), ' '.join('%.3f' % o for o in O[:5]), A * sum(v) / math.sqrt(3), sum(1 for o in Og if o < 2.3))

def oku():
    E = {}
    for k in KAY:
        r = g.oku1('%s/03_site/b6_%s/run.out' % (B, k))
        if r is None: print('b6_%s YOK' % k); continue
        X = konum4(r['t'])
        if len(X) != 65: g.dur('b6_%s: %d atom okundu' % (k, len(X)))
        print('b6_%s: JD %d bfgs %d adim %d F %.5f P %+.2f kbar | E %.8f Ry | %s | %s' % (k, r['jd'], r['bf'], r['ns'], r['F'] or 0, r['P'] or 0, r['E'], incevre(X), r['w']))
        if r['jd'] and r['bf']: E[k] = r['E']
    if len(E) < 3: print('### K17: 3/3 gerekir; karar yok'); return
    dA, dC = (E['A'] - E['B']) * RY, (E['C'] - E['B']) * RY; D = min(dA, dC)
    print('dE(A_In - B_In) = %+.4f eV | dE(C_In - B_In) = %+.4f eV  (Bi25GaO39: +0.744 / +0.828; Bi24Ga2O39 2A/2C: 0 / +0.011)' % (dA, dC))
    v = ('tercih var: yalin cift GEREKMEZ (boyut/koordinasyon yeterli)' if D >= 0.30 else 'tercih yok: Bi_tet\'e ozgu (yalin cift ile tutarli)' if abs(D) <= 0.10
         else 'kismi tercih' if D > 0.10 else 'bosluk In tetrahedronundan KACAR')
    print('K18 D_In = %+.3f eV -> %s' % (D, v))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b6.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
