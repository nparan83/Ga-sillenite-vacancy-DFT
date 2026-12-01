#!/usr/bin/env python3
# ga_b1.py : SilenitB B1 - Bi2Ga4O9 (Pbam, mullit tipi; silenitle birlikte bulunan faz) referansi: COD 2104767 (Friedrich ve ark.,
# Acta Cryst. B66 (2010) 323, ortam basinci, 293 K, a 7.9264 b 8.2922 c 5.8892 A) -> vc-relax 90/360 -> scf 80/320 + hull/ayrisma.
# CIF indirme (TRUBA): curl -s https://www.crystallography.net/cod/2104767.cif -o 06_ref/cif/2104767.cif
# Kullanim (dizin /arf/scratch/nparan/SilenitB): python3 99_analiz/ga_b1.py uret | scf | oku
# ONCEDEN YAZILAN OLCUTLER (01.12.2026, sonuc gorulmeden):
#  R1' vc JD + bfgs, scf JD; kafes CIF'in %3 icinde; Ga 4'lu (tetrahedral) ve 6'li (oktahedral) koordinasyon korunur (Ga-O < 2.3 A).
#  K11 dH_bin = E(Bi2Ga4O9) - E(Bi2O3) - 2 E(Ga2O3) (oksit->oksit). < 0: Bi2Ga4O9 PBE'de ikililere gore kararli (deneyle uyumlu);
#      >= 0: raporlanir, PBE hatasi notu.
#  K12 hull: Bi25GaO39 icin iki ayrisma (12.5 Bi2O3 + 0.5 Ga2O3 | 12.25 Bi2O3 + 0.25 Bi2Ga4O9); metne girecek deger = minimumu.
#  K13 dEd' = E(Bi24Ga2O39, 2A) - 46/49 E(Bi25GaO39) - 13/49 E(Bi2Ga4O9). |dEd'| < 10 meV/atom -> 'belirsiz' ifadesi kalir;
#      > +10 meV/atom -> 'Bi25GaO39 + Bi2Ga4O9'a gore kararsiz' yazilir; < -10 -> 'kararli' yazilir.
import sys, os, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_ref as gr
B, RY = g.B, 13.605693
R = B + '/06_ref'; CIF = R + '/cif/2104767.cif'; AD = 'bBGO'
gr.SP['Bi'] = ('208.980', 'Bi_ONCV_PBE-1.0.upf')
F = dict(cif='2104767', nat=30, k='4 4 6', occ="occupations='smearing', smearing='gaussian', degauss=0.005")

def girdi(ad, calc, ec, V, X):
    els = ['Bi', 'Ga', 'O']
    s = "&control\n  calculation='%s', prefix='%s', outdir='./out', pseudo_dir='%s/00_pseudo'\n  tprnfor=.true., tstress=.true., forc_conv_thr=1.0d-4, etot_conv_thr=1.0d-5\n/\n" % (calc, ad, B)
    s += "&system\n  ibrav=0, nat=%d, ntyp=3, ecutwfc=%.1f, ecutrho=%.1f, %s\n/\n&electrons\n  conv_thr=1.0d-10, mixing_beta=0.3\n/\n" % (len(X), ec, 4 * ec, F['occ'])
    if calc == 'vc-relax': s += "&ions\n/\n&cell\n  cell_dofree='all', press_conv_thr=0.2\n/\n"
    s += 'ATOMIC_SPECIES\n' + ''.join('  %s %s %s\n' % (e, *gr.SP[e]) for e in els)
    s += 'CELL_PARAMETERS angstrom\n' + ''.join('  %14.9f %14.9f %14.9f\n' % tuple(v) for v in V)
    s += 'ATOMIC_POSITIONS crystal\n' + ''.join('  %-3s %13.9f %13.9f %13.9f\n' % (e, *p) for e, p in X)
    return s + 'K_POINTS automatic\n  %s 0 0 0\n' % F['k']

def koor(V, X):                                   # her Ga icin Ga-O < 2.3 A bag sayisi ve mesafeler
    out = []
    for e, p in X:
        if e != 'Ga': continue
        d = sorted(math.sqrt(sum(sum(((q[j] - p[j] + .5) % 1 - .5) * V[j][k] for j in range(3)) ** 2 for k in range(3))) for e2, q in X if e2 == 'O')
        out.append(tuple(round(x, 3) for x in d if x < 2.3))
    return sorted(set(out))

def uret():
    if not os.path.exists(CIF): g.dur('CIF yok: ' + CIF)
    cel, X = gr.cif(CIF)
    if abs(cel[0] - 7.9264) > 0.005 or abs(cel[1] - 8.2922) > 0.005: g.dur('CIF hucresi beklenen (ortam basinci) degil: %s' % cel[:3])
    n = {e: sum(1 for x, _ in X if x == e) for e in ('Bi', 'Ga', 'O')}
    if n != {'Bi': 4, 'Ga': 8, 'O': 18}: g.dur('atom sayimi %s' % n)
    X = sorted(X, key=lambda a: ['Bi', 'Ga', 'O'].index(a[0])); V = gr.vek(*cel)
    g.yaz('%s/%s_vc' % (R, AD), girdi(AD + '_vc', 'vc-relax', 90, V, X))
    print('Bi2Ga4O9: CIF a,b,c %.4f %.4f %.4f | %s | Ga-O<2.3: %s' % (*cel[:3], n, koor(V, X)))
    open(B + '/job_b1.sh', 'w').write(g.HEAD.replace('@J@', 'gaB_b1').replace('@T@', '06:00:00') + JB.replace('@B@', B))
    print('yazildi: 06_ref/%s_vc/run.in, job_b1.sh' % AD)

JB = """cd @B@ || exit 1
( cd 06_ref/bBGO_vc && [ ! -s run.out ] && mpirun pw.x -npool 4 -in run.in > run.out )
grep -q 'JOB DONE' 06_ref/bBGO_vc/run.out && grep -q 'bfgs converged' 06_ref/bBGO_vc/run.out || { echo "### vc-relax yakinsamadi -> scf yok"; exit 1; }
python3 99_analiz/ga_b1.py scf || exit 1
( cd 06_ref/bBGO_scf && mpirun pw.x -npool 4 -in run.in > run.out )
if grep -q 'JOB DONE' 06_ref/bBGO_scf/run.out; then rm -f 06_ref/bBGO_vc/out/*.wfc[0-9]* 06_ref/bBGO_vc/out/*.save/wfc* 06_ref/bBGO_scf/out/*.wfc[0-9]* 06_ref/bBGO_scf/out/*.save/wfc*; echo "temizlik: gecici dalga fonksiyonlari silindi"; fi
"""

def scf():
    V, X = gr.son_yapi(open('%s/%s_vc/run.out' % (R, AD)).read())
    if len(X) != F['nat']: g.dur('son yapida %d atom' % len(X))
    g.yaz('%s/%s_scf' % (R, AD), girdi(AD + '_scf', 'scf', 80, V, X)); print('yazildi: 06_ref/%s_scf/run.in' % AD)

def ref(name):
    t = open('%s/06_referans/%s.out' % (g.F, name), errors='ignore').read()
    return float(re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t, re.M)[-1])

def oku():
    rv, rs = g.oku1('%s/%s_vc/run.out' % (R, AD)), g.oku1('%s/%s_scf/run.out' % (R, AD))
    if rv is None: g.dur('vc YOK')
    cel, _ = gr.cif(CIF); V, X = gr.son_yapi(rv['t']); ln = [math.sqrt(sum(x * x for x in v)) for v in V]
    dl = [100 * (x / y - 1) for x, y in zip(ln, cel[:3])]
    print('vc: JD %d bfgs %d adim %d P %.2f kbar | a,b,c %.4f %.4f %.4f (CIF %+.2f/%+.2f/%+.2f %%) | %s' % (rv['jd'], rv['bf'], rv['ns'], rv['P'], *ln, *dl, rv['w']))
    ko = koor(V, X); print('Ga-O < 2.3 A:', ko)
    ok = rv['jd'] and rv['bf'] and rs is not None and rs['jd'] and max(abs(x) for x in dl) <= 3 and sorted({len(k) for k in ko}) == [4, 6]
    print("R1': %s" % ('gecti' if ok else 'GECMEDI -> enerji kullanilmaz'))
    if not ok: return
    eB = rs['E'] / 2; eBi2O3 = ref('Bi2O3') / 4; eGa2O3 = g.oku1(R + '/bGa2O3_scf/run.out')['E'] / 4; eO2 = gr.E_O2
    eS39 = g.oku1(B + '/03_site/gaB_rel/run.out')['E']; eS40 = g.oku1(B + '/02_O40/gaS_rel/run.out')['E']; e2A = g.oku1(B + '/03_site/ga2A_rel/run.out')['E']
    print('scf 80/320: E %.8f Ry (P %.2f kbar) | %.8f Ry/f.u.' % (rs['E'], rs['P'], eB))
    dHb = (eB - eBi2O3 - 2 * eGa2O3) * RY
    print('K11 dH_bin(Bi2Ga4O9 <- Bi2O3 + 2 Ga2O3) = %+.3f eV/f.u. (%+.1f meV/atom) -> %s' % (dHb, dHb / 15 * 1000, 'ikililere gore kararli' if dHb < 0 else 'KARARSIZ (PBE)'))
    h1 = (eS39 - 12.5 * eBi2O3 - 0.5 * eGa2O3) * RY; h2 = (eS39 - 12.25 * eBi2O3 - 0.25 * eB) * RY
    h40 = (eS40 - 12.25 * eBi2O3 - 0.25 * eB - 0.5 * eO2) * RY
    print('K12 hull Bi25GaO39: vs Bi2O3+Ga2O3 %+.3f eV (%+.4f eV/atom) | vs Bi2O3+Bi2Ga4O9 %+.3f eV (%+.4f eV/atom) -> metne: %+.4f eV/atom' % (h1, h1 / 65, h2, h2 / 65, min(h1, h2) / 65))
    print('    Bi25GaO40 vs 12.25 Bi2O3 + 0.25 Bi2Ga4O9 + 1/2 O2 (ham): %+.3f eV (%+.4f eV/atom)' % (h40, h40 / 66))
    dEd = (e2A - 46 / 49 * eS39 - 13 / 49 * eB) * RY
    print("K13 dEd'(Bi24Ga2O39 -> 46/49 Bi25GaO39 + 13/49 Bi2Ga4O9) = %+.3f eV/f.u. (%+.2f meV/atom) -> %s" % (dEd, dEd / 65 * 1000,
          'belirsiz (ifade kalir)' if abs(dEd / 65 * 1000) < 10 else ('kararsiz' if dEd > 0 else 'kararli')))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['uret']: uret()
    elif a == ['scf']: scf()
    elif a == ['oku']: oku()
    else: g.dur('kullanim: ga_b1.py uret | scf | oku')
