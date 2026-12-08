#!/usr/bin/env python3
# ga_b5.py : SilenitB B5 - bag analizi: "iki elektron nereye gidiyor?" Lowdin (PAW projwfc) yukleri + BVS, tum bosluk konfigurasyonlari.
# PAW scf 60/480 k2 + projwfc (ga_elek.py ile ayni ayarlar) relakse SG15 geometrilerinde: A, C (en dusuk: gaC_rel/b3_C_*), D1, D2,
# 2A, 2C (en dusuk: ga2C_rel/b3_2C_*). S (Bi25GaO40) ve B icin mevcut 05_elek/ga{S,B}_paw/proj.out kullanilir (yeniden kosulmaz).
# Kullanim (dizin /arf/scratch/nparan/SilenitB): python3 99_analiz/ga_b5.py uret | oku     Is: sbatch -J b5_A job_b5.sh A (C D1 D2 2A 2C)
# ONCEDEN YAZILAN OLCUTLER (04.12.2026, sonuc gorulmeden):
#  L1 scf ve projwfc JOB DONE; spilling <= 0.03.
#  L2 (Bi25GaO39, S'e gore) dq = q(konf) - q(S) her katyon icin (en yakin ayni-element eslemesi). 'indirgenme Bi_tet'te yerel' <=>
#     dq(Bi_tet) tum katyonlar arasinda en buyuk VE toplam pozitif katyon dq'sunun >= %50'si. Degilse 'yayilmis' yazilir.
#  L3 BVS (R0 Bi(III)-O 2.09 [ilk TRUBA kosusu 2.094], Ga(III)-O 1.730 A, b 0.37, kesme 3.5 A; [lit] Brese & O'Keeffe, Acta Cryst. B47 (1991) 192 - metinden
#     once kaynakta teyit): Bi_tet ve Ga icin raporlanir; yorum yalniz karsilastirmali (konfigurasyonlar arasi), mutlak degerlik iddiasi yok.
import sys, os, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_elek as ge
B, RY = g.B, 13.605693
E5 = B + '/05_elek'; A0 = ge.A0
ADAY = {'A': ['gaA_rel'], 'C': ['gaC_rel', 'b3_C_s1', 'b3_C_s2'], 'D1': ['f5_D1'], 'D2': ['f5_D2'],
        '2A': ['ga2A_rel'], '2C': ['ga2C_rel', 'b3_2C_s1', 'b3_2C_s2']}
R0 = {'Bi': 2.09, 'Ga': 1.730}                    # Brese & O'Keeffe 1991 Tablo 1 (O): Bi(III) 2.09, Ga(III) 1.730 (PDF ile teyit 08.12.2026; ilk surum 2.094 = Brown & Altermatt degeri)

def kaynak(k):                                    # en dusuk enerjili yakinsamis aday
    R = [(g.oku1('%s/03_site/%s/run.out' % (B, d)), d) for d in ADAY[k]]
    R = [(r, d) for r, d in R if r and r['jd'] and r['bf']]
    if not R: g.dur(k + ': yakinsamis kaynak yok')
    r, d = min(R, key=lambda x: x[0]['E']); X = g2.konum(r['t'])
    if len(X) != 65: g.dur('%s: %d atom' % (d, len(X)))
    return open('%s/03_site/%s/run.in' % (B, d)).read(), X, d

def uret():
    for k in ADAY:
        T, X, d = kaynak(k); t = re.sub(r'(?is)&(ions|cell)\b[^/]*/[ \t]*\n?', '', ge.konum_koy(T, X))
        ne = sum({'Bi': 15, 'Ga': 13, 'O': 6}[e] for e, _ in X)
        for kk, v in (('calculation', "'scf'"), ('prefix', "'b5_%s'" % k), ('outdir', "'./out'"), ('ecutwfc', '60.0'), ('ecutrho', '480.0'), ('tprnfor', '.false.'), ('tstress', '.false.')): t = g.setk(t, kk, v)
        t = re.sub(r'(?i)(&system)', r'\1\n  nbnd = %d,' % (ne // 2 + 40), t, count=1)
        for e, u in ge.PAW.items():
            if not os.path.exists('%s/00_pseudo/%s' % (B, u)): g.dur('PAW pseudo yok: ' + u)
            t, c = re.subn(r'(?im)^([ \t]*%s[ \t]+[0-9.]+[ \t]+)\S+\.upf[ \t]*$' % e, r'\g<1>' + u, t)
            if c != 1: g.dur('ATOMIC_SPECIES %s %d kez' % (e, c))
        D = '%s/b5_%s_paw' % (E5, k)
        if os.path.exists(D + '/run.out'): g.dur(D + ': run.out var')
        g.yaz(D, ge.kprep(t, 2))
        open(D + '/proj.in', 'w').write("&projwfc\n  prefix='b5_%s', outdir='./out', degauss=0.01, DeltaE=0.02, filpdos='pdos/b5_%s'\n/\n" % (k, k))
        print('b5_%s: kaynak 03_site/%s | N = %d, nbnd %d | yazildi: 05_elek/b5_%s_paw' % (k, d, ne, ne // 2 + 40, k))
    open(B + '/job_b5.sh', 'w').write(g.HEAD.replace('@J@', 'gaB_b5').replace('@T@', '02:00:00') + JOB.replace('@B@', B))
    print('yazildi: job_b5.sh (temizlikli)')

JOB = """cd @B@/05_elek/b5_$1_paw || exit 1
[ -s run.out ] && { echo "### run.out var -> DUR"; exit 1; }
mpirun pw.x -npool 2 -in run.in > run.out
grep -q 'JOB DONE' run.out || { echo "### PAW scf bitmedi -> projwfc yok"; exit 1; }
mkdir -p pdos; mpirun projwfc.x -npool 2 -in proj.in > proj.out
grep -q 'JOB DONE' proj.out && rm -f out/*.wfc[0-9]* out/*.save/wfc* && echo "temizlik: gecici dalga fonksiyonlari silindi"
"""

def lowdin(f):
    t = open(f, errors='ignore').read(); Q = {}
    for a, q, l, v in re.findall(r'Atom #\s*(\d+): total charge =\s*([\d.]+), ([spd]) =\s*([\d.]+)', t):
        Q.setdefault(int(a) - 1, {'q': float(q)})[l] = float(v)
    sp = re.findall(r'Spilling Parameter:\s*([\d.]+)', t)
    return Q, (float(sp[-1]) if sp else float('nan')), int('JOB DONE' in t)

def bvs(X, i):
    e, x = X[i]; s = 0.
    for f, y in X:
        if f != 'O': continue
        d = g2.boy(g2.fark(y, x), A0)
        if d < 3.5: s += math.exp((R0[e] - d) / 0.37)
    return s

def esle(X, Y):                                   # Y (konfig) katyonlari -> X (S) indeksi, ayni element en yakin
    m = {}
    for j, (e, y) in enumerate(Y):
        if e == 'O': continue
        m[j] = min((i for i, (f, _) in enumerate(X) if f == e), key=lambda i: g2.boy(g2.fark(X[i][1], y), A0))
    return m

def oku():
    XS = g.oku1(B + '/02_O40/gaS_rel/run.out'); XS = g2.konum(XS['t']); QS, spS, _ = lowdin(E5 + '/gaS_paw/proj.out')
    bS = g2.geo(XS, A0)['bt']; iGa = [i for i, (e, _) in enumerate(XS) if e == 'Ga'][0]
    print('S (Bi25GaO40): Bi_tet q %.3f s %.3f p %.3f BVS %.2f | Ga q %.3f BVS %.2f | spilling %.4f' % (QS[bS]['q'], QS[bS]['s'], QS[bS]['p'], bvs(XS, bS), QS[iGa]['q'], bvs(XS, iGa), spS))
    rB = g.oku1(B + '/03_site/gaB_rel/run.out')
    for k in ['B'] + list(ADAY):
        if k == 'B': X, d, f = g2.konum(rB['t']), 'gaB_rel', E5 + '/gaB_paw/proj.out'
        else:
            _, X, d = kaynak(k); f = '%s/b5_%s_paw/proj.out' % (E5, k)
        if not os.path.exists(f): print('== %s: proj.out YOK' % k); continue
        Q, sp, jd = lowdin(f); n = len(Q)
        print('== %s (%s) | projwfc JD %d spilling %.4f | L1 %s' % (k, d, jd, sp, 'gecti' if jd and sp <= 0.03 and n == len(X) else 'GECMEDI'))
        if k.startswith('2'):
            for i, (e, x) in enumerate(X):
                if e == 'Ga': print('   Ga #%d: q %.3f s %.3f p %.3f BVS %.2f' % (i + 1, Q[i]['q'], Q[i]['s'], Q[i]['p'], bvs(X, i)))
            continue
        bt = g2.geo(X, A0)['bt']; m = esle(XS, X)
        dq = {j: Q[j]['q'] - QS[m[j]]['q'] for j in m}; pos = sum(v for v in dq.values() if v > 0)
        top = sorted(dq, key=lambda j: -dq[j])[:3]
        nb = sum(1 for e, y in X if e == 'O' and g2.boy(g2.fark(y, X[bt][1]), A0) < 2.6)
        print('   Bi_tet #%d: q %.3f (dq %+.3f) s %.3f (ds %+.3f) p %.3f (dp %+.3f) | Bi_tet-O < 2.6 A: %d | BVS %.2f (S %.2f)' % (
            bt + 1, Q[bt]['q'], dq[bt], Q[bt]['s'], Q[bt]['s'] - QS[bS]['s'], Q[bt]['p'], Q[bt]['p'] - QS[bS]['p'], nb, bvs(X, bt), bvs(XS, bS)))
        j = [j for j in m if X[j][0] == 'Ga'][0]
        print('   Ga: q %.3f (dq %+.3f) BVS %.2f | en buyuk dq: %s | toplam pozitif katyon dq %.3f, O toplam dq %+.3f' % (
            Q[j]['q'], dq[j], bvs(X, j), ', '.join('%s#%d %+.3f' % (X[i][0] if i != bt else 'Bi_tet', i + 1, dq[i]) for i in top), pos,
            sum(Q[i]['q'] for i, (e, _) in enumerate(X) if e == 'O') - sum(QS[i]['q'] for i, (e, _) in enumerate(XS) if e == 'O')))
        yer = top[0] == bt and dq[bt] >= 0.5 * pos
        print('   L2: indirgenme %s' % ('Bi_tet\'te yerel' if yer else 'YAYILMIS (Bi_tet en buyuk degil ya da < %50)'))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b5.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
