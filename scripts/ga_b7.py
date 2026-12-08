#!/usr/bin/env python3
# ga_b7.py : SilenitB B7 - AI hakem turu 2 (08.12.2026) kontrolleri, relaksasyonlar. Govde-merkezi tetrahedral sitede 2x2 tasarim:
#   buyuk + yalin cift: Bi (var) | buyuk + yalin ciftsiz: La3+ (Shannon VI 1.032 A) | kucuk + yalin cift: Sb3+ (VI 0.76 A) | kucuk + ciftsiz: In (var).
# Yapilar (a = 10.3625 A, 80/320, k2, nspin 1; sablon 03_site/gaB_rel/run.in, ntyp 4):
#   b7_{La,Sb}_B, b7_{La,Sb}_A : TARAFSIZ - 02_O40/gaS_rel son konumlari, Bi_tet -> M (merkezde), B ya da A oksijeni cikarilir, +-0.03 A sarsma (tohum 20261208).
#   b7_{La,Sb}_C              : relakse bolunmus C (b3_C_s1), Bi_tet -> M (b6_C ile ayni yol).
#   b7_In_Bu                  : In icin tarafsiz B (hakem: b6_B In'i Bi'nin kaymis konumundan baslatti).
#   b7_Bc                     : Bi25GaO39 B, Bi_tet merkezde (0.5,0.5,0.5) SABIT, digerleri relaks -> merkezden kaymanin enerjisi.
# Kullanim: python3 99_analiz/ga_b7.py uret | oku ; is: sbatch -t 24:00:00 -J <ad> job_site.sh <ad>
# ONCEDEN YAZILAN OLCUTLER (08.12.2026, sonuc gorulmeden):
#  K22 8/8 JD + bfgs (zaman asiminda son bloktan devam; karar yalniz yakinsamis kosumlarla).
#  K23 tanimlayici (tum katyonlar icin ayni): D'_M = E(C_M) - E(B_M) [tetrahedral olmayan en dusuk - govde tetrahedronu] ve
#      D_M = min(E(A_M), E(C_M)) - E(B_M). Kategoriler: >= +0.30 eV 'secer'; |.| <= 0.10 'tercih yok'; <= -0.10 'kacar'; arasi 'kismi'.
#  K24 karar tablosu: Sb secer & La secmez -> yalin cift kurali (baslik 'lone pair'); Sb secer & La secer -> boyut yeterli, yalin cift
#      ayrilamaz; Sb secmez & La secmez -> Bi'ye ozgu (baslik 'bismuth'); Sb secmez & La secer -> boyut kurali (yalin cift degil).
#  K25 In: E(b7_In_Bu) - E(b6_B) < -0.050 eV -> dusuk olan kullanilir, D_In yeniden; D_In > -0.10 olursa In ifadesi degisir.
#  K26 Bc: dE_c = E(b7_Bc) - E(gaB_rel) raporlanir. dE_c > 0.744 eV (A-B) -> merkezden kayma olmadan B tercih edilmezdi ('kayma gerekli').
#  K27 her yapi icin M [111] kaymasi, M-O < 2.8 A, bos site siniflamasi (ga_b3.sinif) raporlanir.
import sys, os, re, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_f5 as g5
import ga_elek as ge
import ga_b3 as b3
B, RY, A = g.B, 13.605693, g5.A
EL = {'La': ('La_ONCV_PBE-1.0.upf', '138.905', 11), 'Sb': ('Sb_ONCV_PBE-1.0.upf', '121.760', 15), 'In': ('In_ONCV_PBE-1.0.upf', '114.818', 13)}
KUR = {'b7_La_B': ('La', 'B'), 'b7_La_A': ('La', 'A'), 'b7_La_C': ('La', 'C'), 'b7_Sb_B': ('Sb', 'B'), 'b7_Sb_A': ('Sb', 'A'),
       'b7_Sb_C': ('Sb', 'C'), 'b7_In_Bu': ('In', 'B'), 'b7_Bc': ('Bi', 'Bc')}
SITE = {'A': (0.106,) * 3, 'B': (0.613,) * 3}
TOH = 20261208

def konum(t, els=('Bi', 'Ga', 'O', 'La', 'Sb', 'In')):
    k = t.rfind('ATOMIC_POSITIONS'); X = []
    for l in t[k:].splitlines()[1:]:
        w = l.split()
        if len(w) < 4 or w[0] not in els: break
        X.append((w[0], [float(q) for q in w[1:4]]))
    return X

def blok(T, X, sabit=None):                        # ATOMIC_POSITIONS blogunu X ile degistir; sabit = if_pos 0 0 0 olacak atom indeksi
    L = T.splitlines(); i = [q for q, l in enumerate(L) if l.strip().upper().startswith('ATOMIC_POSITIONS')][0]; j = i + 1
    while j < len(L) and L[j].split() and L[j].split()[0] in ('Bi', 'Ga', 'O'): j += 1
    S = ['%-3s %14.10f %14.10f %14.10f%s' % (e, *x, '  0 0 0' if m == sabit else '') for m, (e, x) in enumerate(X)]
    return '\n'.join(L[:i + 1] + S + L[j:]) + '\n'

def tur(T, ad, M):
    t = g.setk(T, 'prefix', "'%s'" % ad)
    if M == 'Bi': return t
    t = g.setk(t, 'ntyp', '4')
    t, c = re.subn(r'(?m)^(ATOMIC_SPECIES[^\n]*\n)', r'\g<1>  %s  %s  %s\n' % (M, EL[M][1], EL[M][0]), t)
    if c != 1: g.dur('ATOMIC_SPECIES bulunamadi')
    return t

def uret():
    for M in EL:
        if not os.path.exists('%s/00_pseudo/%s' % (B, EL[M][0])): g.dur('00_pseudo/%s yok' % EL[M][0])
        if int(round(g.zval(EL[M][0]))) != EL[M][2]: g.dur('%s z_valence %s' % (M, g.zval(EL[M][0])))
    J = open(B + '/job_site.sh').read()
    if 'temizlik' not in J or 'wfc*.dat' in J: g.dur('job_site.sh temizliksiz ya da eski desen')
    T = open(B + '/03_site/gaB_rel/run.in').read()
    if not re.search(r"calculation\s*=\s*'relax'", T) or not re.search(r'nat\s*=\s*65\b', T): g.dur('sablon relax/nat=65 degil')
    X0, S, bt, c0 = b3.S0()
    for ad, (M, s) in KUR.items():
        if s in ('A', 'B'):                                       # tarafsiz: S - O(s), Bi_tet -> M, sarsma
            v = min(S[s], key=lambda i: g5.d(X0[i][1], SITE[s]))
            if g5.d(X0[v][1], SITE[s]) > 0.10: g.dur('%s sitesi bulunamadi' % s)
            R = random.Random(TOH)
            Y = [(M if m == bt else e, [(q + R.uniform(-0.03, 0.03) / A) % 1 for q in x]) for m, (e, x) in enumerate(X0) if m != v]
            t = tur(blok(T, Y), ad, M); kay = 'gaS_rel - O#%d (%s), sarsma tohum %d' % (v, s, TOH)
        elif s == 'C':
            r = g.oku1(B + '/03_site/b3_C_s1/run.out')
            if r is None or not (r['jd'] and r['bf']): g.dur('b3_C_s1 yakinsamamis')
            Y = g2.konum(r['t']); k = g2.geo(Y, A)['bt']; Y = [(M if m == k else e, x) for m, (e, x) in enumerate(Y)]
            t = tur(blok(T, Y), ad, M); kay = 'b3_C_s1 relakse, Bi_tet #%d -> %s' % (k + 1, M)
        else:                                                     # Bc: gaB_rel son konum, Bi_tet merkeze, sabit
            r = g.oku1(B + '/03_site/gaB_rel/run.out')
            Y = g2.konum(r['t']); k = g2.geo(Y, A)['bt']; Y[k] = ('Bi', [0.5, 0.5, 0.5])
            t = tur(blok(T, Y, sabit=k), ad, M); kay = 'gaB_rel relakse, Bi_tet #%d merkeze (0.5,0.5,0.5) ve sabit' % (k + 1)
        n = {e: sum(1 for x, _ in konum(t) if x == e) for e in ('Bi', 'Ga', 'O', M)}
        if len(konum(t)) != 65 or n['O'] != 39: g.dur('%s: sayim %s' % (ad, n))
        g.yaz('%s/03_site/%s' % (B, ad), t); print('%s: %s | %s | yazildi' % (ad, kay, n))

def cevre(X, M):
    i = [j for j, (e, x) in enumerate(X) if e == M and g5.d(x, [.5] * 3) < 1.2]
    if not i: return None, 'merkez katyonu yok'
    i = i[0]; u = g2.fark(X[i][1], [.5] * 3); O = sorted(g5.d(y, X[i][1]) for e, y in X if e == 'O')
    gi = [j for j, (e, _) in enumerate(X) if e == 'Ga'][0]; v = g2.fark(X[gi][1], [0.] * 3)
    return i, '%s [111] %+.3f A, %s-O < 2.8: %d (%s) | Ga [111] %+.3f A' % (M, A * sum(u) / math.sqrt(3), M, sum(1 for o in O if o < 2.8),
                                                                           ' '.join('%.3f' % o for o in O[:5]), A * sum(v) / math.sqrt(3))

def kat(D):
    return 'SECER' if D >= 0.30 else ('tercih yok' if abs(D) <= 0.10 else ('KACAR' if D <= -0.10 else 'kismi'))

def oku():
    X0, S, bt, c0 = b3.S0(); E = {}
    for ad, (M, s) in KUR.items():
        r = g.oku1('%s/03_site/%s/run.out' % (B, ad))
        if r is None: print('%s YOK' % ad); continue
        X = konum(r['t'])
        if len(X) != 65: print('%s: %d atom okundu' % (ad, len(X))); continue
        sn = b3.sinif(X, X0, S)[0]; _, cv = cevre(X, M)
        print('%s: JD %d bfgs %d adim %d F %.5f P %+.2f kbar | E %.8f Ry | %s | %s | %s' % (ad, r['jd'], r['bf'], r['ns'], r['F'] or 0,
              r['P'] or 0, r['E'], cv, sn, r['w']))
        if r['jd'] and r['bf']: E[ad] = r['E']
    ref = {k: g.oku1('%s/03_site/%s/run.out' % (B, k)) for k in ('gaB_rel', 'b6_B', 'b6_A', 'b6_C')}
    for M in ('La', 'Sb'):
        k = ['b7_%s_%s' % (M, s) for s in 'BAC']
        if not all(q in E for q in k): print('### K22 %s: 3/3 gerekir; karar yok' % M); continue
        dA, dC = (E[k[1]] - E[k[0]]) * RY, (E[k[2]] - E[k[0]]) * RY; D = min(dA, dC)
        print("K23 %s: dE(A-B) %+.4f | dE(C-B) %+.4f eV | D' = %+.3f (%s) | D = %+.3f (%s)" % (M, dA, dC, dC, kat(dC), D, kat(D)))
    if 'b7_In_Bu' in E and all(ref[q] for q in ('b6_B', 'b6_A', 'b6_C')):
        dB = (E['b7_In_Bu'] - ref['b6_B']['E']) * RY; eB = min(E['b7_In_Bu'], ref['b6_B']['E'])
        DIn = (min(ref['b6_A']['E'], ref['b6_C']['E']) - eB) * RY; DpIn = (ref['b6_C']['E'] - eB) * RY
        print("K25 In: E(Bu) - E(b6_B) = %+.4f eV -> %s | D_In = %+.3f (%s) | D'_In = %+.3f (%s)" % (dB, 'tarafsiz daha dusuk, kullanilir'
              if dB < -0.050 else 'b6_B gecerli', DIn, kat(DIn), DpIn, kat(DpIn)))
    if 'b7_Bc' in E and ref['gaB_rel']:
        d = (E['b7_Bc'] - ref['gaB_rel']['E']) * RY
        print('K26 Bc: E(Bi_tet merkezde) - E(B) = %+.4f eV -> %s' % (d, "merkezden kayma GEREKLI (A'nin ustunde)" if d > 0.744 else 'B merkezde de A altinda'))
    if all(('b7_%s_%s' % (M, s)) in E for M in ('La', 'Sb') for s in 'BAC'):
        sec = {M: (E['b7_%s_C' % M] - E['b7_%s_B' % M]) * RY >= 0.30 for M in ('La', 'Sb')}
        print('K24 karar:', {(True, False): 'YALIN CIFT KURALI', (True, True): 'boyut yeterli, yalin cift ayrilamaz',
                             (False, False): "Bi'YE OZGU", (False, True): 'BOYUT KURALI'}[(sec['Sb'], sec['La'])], '(Sb secer: %s, La secer: %s)' % (sec['Sb'], sec['La']))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b7.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
