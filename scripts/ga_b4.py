#!/usr/bin/env python3
# ga_b4.py : SilenitB B4 - spin-yorunge (SOC) duzeltmesi. SG15'te tam relativistik Bi YOK (sg15 2020 tarball) -> ayni pslibrary 1.0.0
# PAW ailesinin tam relativistik (rel-) surumleriyle: D_SOC = gap(FR, noncolin + lspinorb) - gap(SR, mevcut 05_elek/ga{S,B}_paw).
# Ayarlar SR PAW koşumuyla ayni (60/480, k2, gaussian 0.005, ayni geometri); nbnd = N + 80 (spinor). D_SOC makas olarak PBE ve HSE06
# gap'lerine eklenir. Pseudo indirme (TRUBA, 00_pseudo/): curl -s -m 60 -f -O https://pseudopotentials.quantum-espresso.org/upf_files/<dosya>
# Kullanim: python3 99_analiz/ga_b4.py uret | oku ; is: sbatch -J b4_S job_b4.sh S (B)
# ONCEDEN YAZILAN OLCUTLER (06.12.2026, sonuc gorulmeden):
#  K20 FR scf JOB DONE ve ciktida spin-orbit hesabi teyidi; SR XML mevcut.
#  K21 duzeltilmis HSE06 gap'leri g(B)+D_B, g(S)+D_S. Model ayrimi KORUNUR <=> (g(B)+D_B) - (g(S)+D_S) >= 1.0 eV VE B'nin deney araligina
#      (2.68-2.99 eV) uzakligi S'ninkinden kucuk (HS3 ile ayni kural). Degilse ayrim iddiasi zayiflatilir.
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ga_f1 as g
import ga_elek as ge
B, E5 = g.B, g.B + '/05_elek'
FR = {'Bi': 'Bi.rel-pbe-dn-kjpaw_psl.1.0.0.UPF', 'Ga': 'Ga.rel-pbe-dnl-kjpaw_psl.1.0.0.UPF', 'O': 'O.rel-pbe-n-kjpaw_psl.1.0.0.UPF'}
HSE = {'S': 2.040, 'B': 3.201}; PBE4 = {'S': 0.871, 'B': 2.210}     # 99_analiz/ga_tablolar.txt T4 (kontrol oku'da)

def uret():
    for e, u in FR.items():
        if not os.path.exists('%s/00_pseudo/%s' % (B, u)): g.dur('FR pseudo yok: 00_pseudo/' + u)
    for y in ('S', 'B'):
        T = open('%s/ga%s_paw/run.in' % (E5, y)).read()
        ne = int(re.search(r'nbnd\s*=\s*(\d+)', T).group(1)) - 40; ne *= 2       # SR koşumunda nbnd = N/2 + 40
        t = g.setk(T, 'prefix', "'b4_%s_so'" % y)
        t = re.sub(r'nbnd\s*=\s*\d+', 'nbnd = %d' % (ne + 80), t, count=1)
        t = re.sub(r'(?i)(&system)', r'\1\n  noncolin = .true.,\n  lspinorb = .true.,', t, count=1)
        for e, u in ge.PAW.items():
            t, c = re.subn(re.escape(u), FR[e], t)
            if c != 1: g.dur('%s: %s %d kez' % (y, u, c))
        D = '%s/b4_%s_so' % (E5, y); g.yaz(D, t)
        print('b4_%s_so: sablon 05_elek/ga%s_paw | N = %d, nbnd %d, noncolin + lspinorb, FR PAW | yazildi' % (y, y, ne, ne + 80))
    open(B + '/job_b4.sh', 'w').write(g.HEAD.replace('@J@', 'gaB_b4').replace('@T@', '08:00:00') + JOB.replace('@B@', B))
    print('yazildi: job_b4.sh (temizlikli)')

JOB = """cd @B@/05_elek/b4_$1_so || exit 1
[ -s run.out ] && { echo "### run.out var -> DUR"; exit 1; }
mpirun pw.x -npool 2 -in run.in > run.out
grep -q 'JOB DONE' run.out && rm -f out/*.wfc[0-9]* out/*.save/wfc* && echo "temizlik: gecici dalga fonksiyonlari silindi"
"""

def bant_so(f):                                   # spinor: her bant tek elektron -> VBM = bant N
    t = open(f, errors='ignore').read()
    ne = int(round(float(re.search(r'<nelec>\s*([\d.eE+-]+)', t).group(1))))
    K = [[float(v) * ge.HA for v in m.split()] for m in re.findall(r'<eigenvalues[^>]*>(.*?)</eigenvalues>', t, re.S)]
    vb = max(k[ne - 1] for k in K); cb = min(k[ne] for k in K)
    return cb - vb, ('<noncolin>true</noncolin>' in t) and ('<spinorbit>true</spinorbit>' in t)

def oku():
    T4 = open(B + '/99_analiz/ga_tablolar.txt').read()
    for y in ('S', 'B'):
        m = re.search(r'%s \(Bi25GaO\d+\): PBE SG15 k4 ([\d.]+) .*?ga%s_hse ([\d.]+)' % (y, y), T4)
        if not m or abs(float(m.group(1)) - PBE4[y]) > 1e-3 or abs(float(m.group(2)) - HSE[y]) > 1e-3: g.dur('T4 ile sabitler uyusmuyor: ' + y)
    G = {}
    for y in ('S', 'B'):
        sr = ge.xml_bant('%s/ga%s_paw/out/ga%s_paw.save/data-file-schema.xml' % (E5, y, y))['gap']
        r = g.oku1('%s/b4_%s_so/run.out' % (E5, y)); x = '%s/b4_%s_so/out/b4_%s_so.save/data-file-schema.xml' % (E5, y, y)
        if r is None or not r['jd'] or not os.path.exists(x): print('b4_%s_so: YOK / JD yok' % y); continue
        so, ok = bant_so(x); txt = open('%s/b4_%s_so/run.out' % (E5, y), errors='ignore').read()
        ok = ok and re.search(r'(?i)spin-orbit', txt) is not None
        G[y] = so - sr
        print('%s: PAW k2 gap SR %.3f | FR+SOC %.3f | D_SOC %+.3f eV | K20 %s | %s' % (y, sr, so, G[y], 'gecti' if ok else 'GECMEDI', r['w']))
        print('   duzeltilmis: PBE k4 %.3f -> %.3f | HSE06 %.3f -> %.3f eV' % (PBE4[y], PBE4[y] + G[y], HSE[y], HSE[y] + G[y]))
    if len(G) < 2: print('### K21: iki model gerekir'); return
    hS, hB = HSE['S'] + G['S'], HSE['B'] + G['B']; dist = lambda v: 0 if 2.68 <= v <= 2.99 else min(abs(v - 2.68), abs(v - 2.99))
    ok = hB - hS >= 1.0 and dist(hB) < dist(hS)
    print('K21 HSE06+SOC: B - S = %.3f eV | deney araligina uzaklik B %.2f, S %.2f eV -> model ayrimi %s' % (hB - hS, dist(hB), dist(hS), 'KORUNUR' if ok else 'ZAYIF'))

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): g.dur('kullanim: ga_b4.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
