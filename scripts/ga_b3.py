#!/usr/bin/env python3
# ga_b3.py : SilenitB B3 - tarafsiz O(1) (12j, C yorungesi) bosluk baslangiclari. v3 bulgusu: C ve 2C, Fe yapisindan miras
# bolunmus O(1)/O(2) bosluklari (bos orgu sitesi D1 tipi). Burada Fe gecmisi yok: 02_O40/gaS_rel son konumlari - C sitesindeki O
# (S #30, (0.0117, 0.2484, 0.3657)), tum atomlar +-0.03 A rastgele sarsma, iki tohum. Bi25GaO39: b3_C_s1/s2 (sablon gaB_rel/run.in);
# Bi24Ga2O39: ayni + Bi_tet -> Ga, b3_2C_s1/s2 (sablon ga2A_rel/run.in). Kullanim: python3 99_analiz/ga_b3.py uret | oku
# ONCEDEN YAZILAN OLCUTLER (01.12.2026, sonuc gorulmeden):
#  K6  4/4 JD + bfgs converged (zaman asiminda: son bloktan devam, ga_f5b gibi; karar yalniz yakinsamis kosumlarla).
#  K7  siniflama: her S oksijen sitesi icin en yakin relakse O mesafesi d; bos site = maks d. 'O(1) boslugu': bos site C/Cp yorungesinde
#      VE ikinci en buyuk d < 0.5 A. 'bolunmus': ikinci en buyuk d >= 0.5 A. Diger: bos sitenin yorungesi.
#  K10 tohum tutarliligi: |E(s1) - E(s2)| <= 10 meV -> tek minimum; degilse dusuk olan kullanilir, ikisi de raporlanir.
#  K8  Bi25GaO39: D25 = min E(b3_C) - E(gaB_rel). >= 0.30 eV -> B taban durum (metin ayni, 'en az' degeri min(0.744, D25));
#      0 <= D25 < 0.30 -> marj metinde, ozet degisir; < 0 -> DUR (B taban durum degil; ana iddia yeniden).
#  K9  Bi24Ga2O39: D24 = min E(b3_2C) - E(ga2A_rel). >= -0.020 eV -> 'tetrahedral tercih yok' ifadesi ayni (en dusuk yine
#      tetrahedral ya da 20 meV icinde); < -0.020 eV -> karsi-olgusalda bosluk tetrahedral olmayan siteyi SECER (ifade degisir:
#      'tercih tersine doner'; iddia guclenir ama metin yeniden yazilir).
import sys, os, re, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_f5 as g5
import ga_elek as ge
B, RY = g.B, 13.605693
A = g5.A
TOH = {'s1': 20261201, 's2': 20261202}
KON = {'C': ('gaB_rel', False), '2C': ('ga2A_rel', True)}
def ad(k, s): return 'b3_%s_%s' % (k, s)

def S0():
    r = g.oku1(B + '/02_O40/gaS_rel/run.out')
    if r is None or not (r['jd'] and r['bf']): g.dur('gaS_rel JD/bfgs yok')
    X = g2.konum(r['t'])
    if len(X) != 66: g.dur('gaS_rel %d atom' % len(X))
    S, sec, bt = g5.siniflar(X); c0 = min(S['C'], key=lambda i: g5.d(X[i][1], g5.C_SITE))
    if g5.d(X[c0][1], g5.C_SITE) > 0.05: g.dur('C sitesi bulunamadi')
    return X, S, bt, c0

def uret():
    J = open(B + '/job_site.sh').read()
    if 'temizlik' not in J or 'wfc*.dat' in J: g.dur('job_site.sh temizliksiz ya da eski desen')
    X, S, bt, c0 = S0()
    for k, (sab, ga) in KON.items():
        T = open('%s/03_site/%s/run.in' % (B, sab)).read()
        if not re.search(r"calculation\s*=\s*'relax'", T) or not re.search(r'nat\s*=\s*65\b', T): g.dur(sab + ': relax/nat=65 degil')
        for s, t0 in TOH.items():
            R = random.Random(t0)
            Y = [('Ga' if (ga and m == bt) else e, [(q + R.uniform(-0.03, 0.03) / A) % 1 for q in x]) for m, (e, x) in enumerate(X) if m != c0]
            n = {e: sum(1 for x, _ in Y if x == e) for e in ('Bi', 'Ga', 'O')}
            if n != ({'Bi': 24, 'Ga': 2, 'O': 39} if ga else {'Bi': 25, 'Ga': 1, 'O': 39}): g.dur('%s sayim %s' % (ad(k, s), n))
            g.yaz('%s/03_site/%s' % (B, ad(k, s)), g.setk(ge.konum_koy(T, Y), 'prefix', "'%s'" % ad(k, s)))
            print('%s: sablon %s | bosaltilan O #%d (%.4f %.4f %.4f) | %s | tohum %d | yazildi' % (
                ad(k, s), sab, c0, *X[c0][1], ' '.join('%s%d' % kv for kv in n.items()), t0))

def sinif(Xr, X0, S):
    iO = [i for i, (e, _) in enumerate(X0) if e == 'O']; Or = [x for e, x in Xr if e == 'O']
    dd = sorted(((min(g5.d(x, X0[i][1]) for x in Or), i) for i in iO), reverse=True)
    orb = lambda i: [k for k, v in S.items() if i in v][0]
    (d1, i1), (d2, i2) = dd[0], dd[1]
    tip = 'bolunmus' if d2 >= 0.5 else ('O(1) boslugu' if orb(i1) in ('C', 'Cp') else 'bosluk ' + orb(i1))
    return '%s | bos site #%d %s (d %.2f A) | ikinci #%d %s (d %.2f A)' % (tip, i1, orb(i1), d1, i2, orb(i2), d2), tip

def oku():
    X0, S, bt, c0 = S0(); E = {}
    ref = {k: g.oku1('%s/03_site/%s/run.out' % (B, v[0])) for k, v in KON.items()}
    old = {'C': g.oku1(B + '/03_site/gaC_rel/run.out'), '2C': g.oku1(B + '/03_site/ga2C_rel/run.out')}
    for k in KON:
        print('== %s | referans %s; eski %s (Fe gecmisli): dE %+.4f eV' % (k, KON[k][0], 'gaC_rel' if k == 'C' else 'ga2C_rel', (old[k]['E'] - ref[k]['E']) * RY))
        for s in TOH:
            r = g.oku1('%s/03_site/%s/run.out' % (B, ad(k, s)))
            if r is None: print('%s YOK' % ad(k, s)); continue
            Xr = g2.konum(r['t']); lab, tip = sinif(Xr, X0, S) if len(Xr) == 65 else ('-', '-')
            print('%s: JD %d bfgs %d adim %d F %.5f P %+.2f kbar | dE %+.4f eV | %s | %s' % (ad(k, s), r['jd'], r['bf'], r['ns'], r['F'] or 0, r['P'] or 0,
                  (r['E'] - ref[k]['E']) * RY, lab, r['w']))
            if r['jd'] and r['bf']: E[(k, s)] = r['E']
    if len(E) < 4: print('### K6: 4/4 JD + bfgs gerekir; karar yok'); return
    for k in KON:
        p = abs(E[(k, 's1')] - E[(k, 's2')]) * RY * 1000
        print('K10 %s: |s1 - s2| = %.1f meV -> %s' % (k, p, 'tek minimum' if p <= 10 else 'FARKLI minimumlar (dusuk olan kullanilir)'))
    D25 = (min(E[('C', s)] for s in TOH) - ref['C']['E']) * RY; D24 = (min(E[('2C', s)] for s in TOH) - ref['2C']['E']) * RY
    print('K8 D25 = %+.3f eV -> %s' % (D25, 'B taban durum' if D25 >= 0.30 else ('B en dusuk, marj < 0.30 eV (ozet degisir)' if D25 >= 0 else 'DUR: B taban durum DEGIL')))
    print('K9 D24 = %+.3f eV -> %s' % (D24, 'tetrahedral tercih yok ifadesi ayni' if D24 >= -0.020 else 'karsi-olgusalda bosluk tetrahedral olmayan siteyi SECER (metin yeniden)'))

if __name__ == '__main__':
    m = sys.argv[1] if len(sys.argv) == 2 else ''
    if m not in ('uret', 'oku'): g.dur('kullanim: ga_b3.py uret | oku')
    uret() if m == 'uret' else oku()
