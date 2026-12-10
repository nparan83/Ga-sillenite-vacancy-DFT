#!/usr/bin/env python3
# ga_b8.py : SilenitB B8 - AI hakem turu 2 tanilari (sabit geometri, 08_b8/). Relakse yapilar: B gaB_rel, A gaA_rel, C b3_C_s1,
# D1 f5_D1, 2A ga2A_rel, 2C b3_2C_s2 (S: 02_O40/gaS_rel).
#   elf_{B,A,C,D1}  : NC 80/320 k2 scf, SABIT dolum (yalitkanlik testi: HO/LU), pp.x ELF (plot_num 8) + ILDOS [HO-1, HO+0.05] eV (plot_num 10).
#   cohp_{S,B,A,C}  : PAW nscf (nosym, nbnd 420; yuk 05_elek/{gaS,gaB}_paw, b5_{A,C}_paw) + LOBSTER 6.0.0 pCOHP (Bi_tet-O ve bir cerceve Bi-O).
#   so_{A,C,2A,2C}  : tam relativistik PAW scf (b4_B_so sablonu, b5_*_paw konumlari); SR esleri b5_*_paw / gaB_paw; B icin b4_B_so mevcut.
#   k3_{B,A,C,2A,2C}: NC scf 3x3x3 (k2 esi = relaksasyonun son enerjisi, ayni geometri).
#   sp_{B,A,C}      : NC scf nspin 2, Bi_tet ayri tur (Bi1) starting_magnetization 0.5 -> kapali kabuk testi.
# Kullanim: python3 99_analiz/ga_b8.py uret | oku ; isler: sbatch -J <ad> job_b8.sh <ad> (so, k3, sp), job_b8e.sh elf_X, job_b8c.sh cohp_X
# ONCEDEN YAZILAN OLCUTLER (08.12.2026, sonuc gorulmeden):
#  K28 ELF: Bi_tet'ten 4 tetrahedral O sitesi yonunde (S konumlari) r = 0.6-1.3 A araliginda maks ELF; 'yonlu lob' = en yuksek isin ile diger
#      uc isinin medyani farki >= 0.15. ILDOS ayni isinlarda raporlanir. Beklenti yazilmaz; dort konfigurasyon icin sonuc raporlanir.
#  K29 elf scf'lerinde HO-LU araligi > 0.5 eV -> yalitkan (kismi dolum yok).
#  K30 SOC: |dE_SOC(X-B)| <= 0.10 eV -> site enerjileri etkilenmez; |dE_SOC(2C-2A)| <= 0.010 eV -> Ga yozlasma ifadesi etkilenmez.
#  K31 k3: |dE(k3) - dE(k2)| <= 0.010 eV (A-B, C-B) ve <= 0.005 eV (2C-2A).
#  K32 spin: |toplam m| < 0.05 muB ve E(sp) - E(ns) > -0.001 eV -> kapali kabuk dogrulanir.
#  K33 COHP: Bi_tet-O ICOHP orbital siniflarina gore (6s, 6p, 5d) S, B, A, C icin raporlanir (sekil asamasinda COHPCAR).
import sys, os, re, math, glob, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_f2 as g2
import ga_f5 as g5
import ga_b3 as b3
B, RY, A = g.B, 13.605693, g5.A
D8 = B + '/08_b8'
GEO = {'S': '02_O40/gaS_rel', 'B': '03_site/gaB_rel', 'A': '03_site/gaA_rel', 'C': '03_site/b3_C_s1', 'D1': '03_site/f5_D1',
       '2A': '03_site/ga2A_rel', '2C': '03_site/b3_2C_s2'}
PAW = {'S': 'gaS_paw', 'B': 'gaB_paw', 'A': 'b5_A_paw', 'C': 'b5_C_paw', '2A': 'b5_2A_paw', '2C': 'b5_2C_paw'}
VAL = {'Bi': 15, 'Ga': 13, 'O': 6}
KUR = [('elf', k) for k in ('B', 'A', 'C', 'D1')] + [('cohp', k) for k in ('S', 'B', 'A', 'C')] + [('so', k) for k in ('A', 'C', '2A', '2C')] + \
      [('k3', k) for k in ('B', 'A', 'C', '2A', '2C')] + [('sp', k) for k in ('B', 'A', 'C')]

def relax(k):
    r = g.oku1('%s/%s/run.out' % (B, GEO[k]))
    if r is None or not (r['jd'] and r['bf']): g.dur(GEO[k] + ' yakinsamamis')
    return r, g2.konum(r['t'])

def blok(T, X):
    L = T.splitlines(); i = [q for q, l in enumerate(L) if l.strip().upper().startswith('ATOMIC_POSITIONS')][0]; j = i + 1
    while j < len(L) and L[j].split() and L[j].split()[0] in ('Bi', 'Ga', 'O', 'Bi1'): j += 1
    return '\n'.join(L[:i + 1] + ['%-3s %14.10f %14.10f %14.10f' % (e, *x) for e, x in X] + L[j:]) + '\n'

def scf(T, ad):
    t = g.setk(g.setk(T, 'calculation', "'scf'"), 'prefix', "'%s'" % ad)
    return re.sub(r'(?ms)^&IONS.*?^/\s*\n', '', t)

def nel(X): return sum(VAL[e if e != 'Bi1' else 'Bi'] for e, _ in X)

def nb(t, n):                                       # nbnd: varsa degistir, yoksa &SYSTEM basina ekle (namelist'te cift anahtar olmasin)
    return g.setk(t, 'nbnd', str(n)) if re.search(r'(?im)^\s*nbnd\s*=', t) else t.replace('&SYSTEM\n', '&SYSTEM\n  nbnd = %d,\n' % n, 1)

def uret():
    for f in ('job_b8.sh', 'job_b8e.sh', 'job_b8c.sh'):
        if not os.path.exists('%s/%s' % (B, f)): g.dur(f + ' yok (once is betiklerini yukleyin)')
    for tip, k in KUR:
        ad = '%s_%s' % (tip, k); d = '%s/%s' % (D8, ad)
        if tip in ('elf', 'k3', 'sp'):
            r, X = relax(k); t = scf(open('%s/%s/run.in' % (B, GEO[k])).read(), ad)
            if tip == 'elf':
                t = re.sub(r'(?m)^\s*(smearing|degauss)\s*=.*\n', '', g.setk(t, 'occupations', "'fixed'"))
                t = nb(t, nel(X) // 2 + 8)
            elif tip == 'k3':
                t, c = re.subn(r'(?m)^(K_POINTS.*\n)\s*2 2 2 0 0 0', r'\g<1>  3 3 3 0 0 0', t)
                if c != 1: g.dur(ad + ': K_POINTS 2 2 2 bulunamadi')
            else:
                bt = g2.geo(X, A)['bt']; X = [('Bi1' if m == bt else e, x) for m, (e, x) in enumerate(X)]
                t = g.setk(t, 'ntyp', '4').replace('&SYSTEM\n', '&SYSTEM\n  nspin = 2,\n  starting_magnetization(4) = 0.5,\n', 1)
                t, c = re.subn(r'(?m)^(ATOMIC_SPECIES[^\n]*\n(?:.*\n){3})', r'\g<1>  Bi1 208.980  Bi_ONCV_PBE-1.0.upf\n', t)
                if c != 1: g.dur(ad + ': ATOMIC_SPECIES')
            g.yaz(d, blok(t, X)); bilgi = '%s son konum, N %d' % (GEO[k], nel(X))
        elif tip == 'so':
            T = open(B + '/05_elek/b4_B_so/run.in').read(); P = open('%s/05_elek/%s/run.in' % (B, PAW[k])).read()
            X = [(w.split()[0], [float(q) for q in w.split()[1:4]]) for w in P[P.rfind('ATOMIC_POSITIONS'):].splitlines()[1:]
                 if len(w.split()) >= 4 and w.split()[0] in ('Bi', 'Ga', 'O')]
            if len(X) != 65: g.dur(ad + ': %d konum' % len(X))
            t = nb(g.setk(T, 'prefix', "'%s'" % ad), nel(X) + 80); g.yaz(d, blok(t, X)); bilgi = '%s konumlari, N %d' % (PAW[k], nel(X))
        else:
            s = '%s/05_elek/%s' % (B, PAW[k]); T = open(s + '/run.in').read(); pre = re.search(r"prefix\s*=\s*'([^']+)'", T)[1]
            if not os.path.isdir('%s/out/%s.save' % (s, pre)): g.dur(ad + ': %s/out/%s.save yok' % (s, pre))
            t = nb(g.setk(T, 'calculation', "'nscf'").replace('&SYSTEM\n', '&SYSTEM\n  nosym = .true.,\n', 1), 420)
            t = re.sub(r"(?m)^(\s*calculation\s*=\s*'nscf'.*)$", r"\1\n  wf_collect = .true.", t, count=1)
            os.makedirs(d, exist_ok=True); open('%s/%s.scf.in' % (d, ad), 'w').write(t)
            shutil.copytree('%s/out/%s.save' % (s, pre), '%s/out/%s.save' % (d, pre), ignore=shutil.ignore_patterns('wfc*'), dirs_exist_ok=True)
            X = [(w.split()[0], [float(q) for q in w.split()[1:4]]) for w in t[t.rfind('ATOMIC_POSITIONS'):].splitlines()[1:]
                 if len(w.split()) >= 4 and w.split()[0] in ('Bi', 'Ga', 'O')]
            bt = g2.geo(X, A)['bt']; fb = [m for m, (e, _) in enumerate(X) if e == 'Bi' and m != bt][0]
            L = ['COHPstartEnergy -14', 'COHPendEnergy 5', 'usebasisset pbeVaspFit2015']
            for c in (bt, fb):
                L += ['cohpBetween atom %d atom %d orbitalWise' % (c + 1, j + 1) for j, (e, y) in enumerate(X) if e == 'O' and g5.d(y, X[c][1]) <= 2.7]
            open(d + '/lobsterin', 'w').write('\n'.join(L) + '\n'); bilgi = '%s yuk, Bi_tet #%d, cerceve Bi #%d, %d bag' % (PAW[k], bt + 1, fb + 1, len(L) - 3)
        print('%s: %s | yazildi' % (ad, bilgi))

def kup(f):                                         # Gaussian cube (pp.x output_format 6): grid, veri (z en hizli)
    L = open(f).read().split('\n'); na = abs(int(L[2].split()[0])); n = [abs(int(L[3 + i].split()[0])) for i in range(3)]
    v = [float(q) for l in L[6 + na:] for q in l.split()]
    if len(v) != n[0] * n[1] * n[2]: g.dur('%s: %d deger, %d beklenir' % (f, len(v), n[0] * n[1] * n[2]))
    return n, v

def ara(n, v, fr):                                  # periyodik uc dogrusal ara degerleme, kesirli koordinat
    p = [(fr[i] % 1) * n[i] for i in range(3)]; i0 = [int(math.floor(q)) for q in p]; w = [p[i] - i0[i] for i in range(3)]; s = 0.
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                s += (w[0] if a else 1 - w[0]) * (w[1] if b else 1 - w[1]) * (w[2] if c else 1 - w[2]) * \
                     v[(((i0[0] + a) % n[0]) * n[1] + (i0[1] + b) % n[1]) * n[2] + (i0[2] + c) % n[2]]
    return s

def isin(d, X, X0, S):
    bt = g2.geo(X, A)['bt']; xb = X[bt][1]; E = {}
    for q in ('elf', 'ild'):
        f = '%s/%s.cube' % (d, q)
        if os.path.exists(f): E[q] = kup(f)
    out = []
    for o in S['B']:
        u = g2.fark(X0[o][1], xb); l = g2.boy(u, A); u = [c / l for c in u]      # 1 A boyunda kesirli birim vektor (duzeltme 10.12: fazladan /A kaldirildi)
        dO = min(g5.d(y, X0[o][1]) for e, y in X if e == 'O')
        row = {'O': o, 'dO': dO}
        for q, (n, v) in E.items():
            vals = [(ara(n, v, [xb[i] + r * u[i] for i in range(3)]), r) for r in [0.6 + 0.05 * k for k in range(15)]]
            row[q] = max(vals)
        out.append(row)
    return out

def oku():
    X0, S, _, _ = b3.S0(); R = {}
    for tip, k in KUR:
        ad = '%s_%s' % (tip, k); d = '%s/%s' % (D8, ad)
        f = d + ('/%s.nscf.out' % ad if tip == 'cohp' else '/run.out'); r = g.oku1(f)
        if r is None or not r['jd']: print('%s YOK / JD yok' % ad); continue
        R[ad] = r
        if tip == 'elf':
            m = re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+(-?[\d.]+)\s+(-?[\d.]+)', r['t'])
            gap = float(m[-1][1]) - float(m[-1][0]) if m else float('nan'); X = g2.konum(open(d + '/run.in').read())
            I = isin(d, X, X0, S); s = ' | '.join('O#%d (O %.2f A): ELF %.3f @%.2f, ILDOS %.4f @%.2f' % (w['O'], w['dO'], *w.get('elf', (0, 0)), *w.get('ild', (0, 0))) for w in I)
            e = sorted((w.get('elf', (0, 0))[0] for w in I), reverse=True); lob = e[0] - sorted(e[1:])[1] if len(e) == 4 else float('nan')
            print('%s: HO-LU %.3f eV (%s) | %s | lob farki %.3f -> %s' % (ad, gap, 'K29 yalitkan' if gap > 0.5 else 'K29 KISMI DOLUM?', s, lob, 'YONLU LOB' if lob >= 0.15 else 'yonlu lob yok'))
        elif tip == 'cohp':
            f = d + '/ICOHPLIST.lobster'
            if not os.path.exists(f): print('%s: ICOHPLIST yok' % ad); continue
            T = open(d + '/%s.scf.in' % ad).read(); X = [w.split()[0] for w in T[T.rfind('ATOMIC_POSITIONS'):].splitlines()[1:] if len(w.split()) >= 4 and w.split()[0] in ('Bi', 'Ga', 'O')]
            Xp = [(w.split()[0], [float(q) for q in w.split()[1:4]]) for w in T[T.rfind('ATOMIC_POSITIONS'):].splitlines()[1:] if len(w.split()) >= 4 and w.split()[0] in ('Bi', 'Ga', 'O')]
            bt = g2.geo(Xp, A)['bt'] + 1; top = {}
            for l in open(f):
                m = re.match(r'\s*\d+\s+([A-Za-z]+)(\d+)(?:_(\w+))?\s+([A-Za-z]+)(\d+)(?:_(\w+))?\s+([\d.]+)\s+.*?(-?[\d.]+)\s*$', l)
                if not m or int(m.group(2)) != bt or not m.group(4).startswith('O'): continue
                o = m.group(3)[:2] if m.group(3) else 'top'; top[o] = top.get(o, 0.) + float(m.group(8))
            print('%s: Bi_tet #%d - O ICOHP (eV, bag toplami): %s' % (ad, bt, ', '.join('%s %.3f' % kv for kv in sorted(top.items()))))
        elif tip == 'k3':
            r2 = g.oku1('%s/%s/run.out' % (B, GEO[k])); R['k2_' + k] = r2
            print('%s: E %.8f Ry (k2 %.8f) | F %.5f' % (ad, r['E'], r2['E'], r['F'] or 0))
        elif tip == 'sp':
            m = re.findall(r'total magnetization\s+=\s+(-?[\d.]+)', r['t']); mt = float(m[-1]) if m else float('nan')
            dE = (r['E'] - g.oku1('%s/%s/run.out' % (B, GEO[k]))['E']) * RY
            print('%s: m_tot %.3f muB | E(sp) - E(ns) %+.4f eV -> %s' % (ad, mt, dE, 'K32 kapali kabuk' if abs(mt) < 0.05 and dE > -0.001 else 'K32 SPIN COZUMU VAR'))
    so = {k: R.get('so_' + k) for k in ('A', 'C', '2A', '2C')}; so['B'] = g.oku1(B + '/05_elek/b4_B_so/run.out')
    sr = {k: g.oku1('%s/05_elek/%s/run.out' % (B, PAW[k])) for k in ('B', 'A', 'C', '2A', '2C')}
    for x, y, lim in (('A', 'B', 0.10), ('C', 'B', 0.10), ('2C', '2A', 0.010)):
        if all(q and q.get('E') for q in (so[x], so[y], sr[x], sr[y])):
            d = ((so[x]['E'] - so[y]['E']) - (sr[x]['E'] - sr[y]['E'])) * RY
            print('K30 SOC %s-%s: dE(FR) %+.4f | dE(SR PAW) %+.4f | dE_SOC %+.4f eV -> %s' % (x, y, (so[x]['E'] - so[y]['E']) * RY, (sr[x]['E'] - sr[y]['E']) * RY, d,
                  'etkilenmez' if abs(d) <= lim else 'ETKILENIR (SOC duzeltmeli deger kullanilir)'))
    for x, y, lim in (('A', 'B', 0.010), ('C', 'B', 0.010), ('2C', '2A', 0.005)):
        if all(('k3_' + q) in R and ('k2_' + q) in R for q in (x, y)):
            d3 = (R['k3_' + x]['E'] - R['k3_' + y]['E']) * RY; d2 = (R['k2_' + x]['E'] - R['k2_' + y]['E']) * RY
            print('K31 k3 %s-%s: k3 %+.4f | k2 %+.4f | fark %+.4f eV -> %s' % (x, y, d3, d2, d3 - d2, 'yakinsak' if abs(d3 - d2) <= lim else 'YAKINSAK DEGIL'))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b8.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
