# 0264: RPA E(a) of Li bcc and E(a,c) of Be hcp with frozen core vs. all electrons correlated (Li: 0182 Li + 0261 e_scan_Li, Be: 0182 eps13).
# usage (Noctua login node): python3 collect_frozen_core.py <run root 29_RPA_RIRS_small_cell_full_kp> > frozen_core_eos.txt
import glob, os, re, sys
import numpy as np

HA_EV = 27.211386
root = sys.argv[1]
keys = {"exx": "E^EXX without q -> 0 correction:", "ec": "RPA correlation energy E_c^RPA:",
        "tot": "Total energy E^DFT-E^xc+E^EXX+E_c^RPA:"}


def energies_of_output(path):
    e = {}
    for line in open(path, errors="replace"):
        for k, s in keys.items():
            if s in line:
                e[k] = float(line.split()[-1])
    return e if len(e) == 3 else None


def scan(paths, pattern):
    rows = {}
    for p in paths:
        m = re.search(pattern, os.path.basename(p))
        e = energies_of_output(p)
        if m and e:
            rows[tuple(float(x) for x in m.groups())] = e
    return rows


def li_a0_b0(rows):
    a = np.array(sorted(rows))[:, 0]
    v = a**3 / 2
    E = np.array([rows[(x,)]["tot"] for x in a])
    p = np.polyfit(v, E, 3)
    r = np.roots(np.polyder(p))
    v0 = min((x.real for x in r if abs(x.imag) < 1e-12 and v.min() * 0.9 < x.real < v.max() * 1.1),
             key=lambda x: np.polyval(p, x))
    b0 = v0 * np.polyval(np.polyder(p, 2), v0) * 29421.02648  # Ha/bohr^3 -> GPa with V in Å^3: convert below
    b0 *= 0.529177210903**3
    rms = np.sqrt(np.mean((np.polyval(p, v) - E) ** 2)) * HA_EV * 1000
    return (2 * v0) ** (1 / 3), b0, rms


def be_a0_c0(rows):
    k = sorted(rows)
    a, c = np.array(k).T
    E = np.array([rows[x]["tot"] for x in k])
    A = np.c_[np.ones(len(E)), a, c, a * a, a * c, c * c]
    p = np.linalg.lstsq(A, E, rcond=None)[0]
    x = np.linalg.solve([[2 * p[3], p[4]], [p[4], 2 * p[5]]], -p[1:3])
    return x[0], x[1], np.sqrt(np.mean((A @ p - E) ** 2)) * HA_EV * 1000


fc = f"{root}/0264_frozen_core_rpa"
ref = f"{root}/0182_li_be_rpa_energy_scans/eps13"
li_fc = scan(glob.glob(f"{fc}/scan_Li/Li_c2400_a*.out"), r"_a([\d.]+)\.out$")
li_ae = scan(glob.glob(f"{root}/0182_li_be_rpa_energy_scans/Li/Li_c2400_a*.out") + glob.glob(f"{root}/0261_gapw_rpa_forces_stress/e_scan_Li/Li_c2400_a*.out"),
             r"_a([\d.]+)\.out$")
be_fc = scan(glob.glob(f"{fc}/scan_Be/Be_c2400_a*_c*.out"), r"_a([\d.]+)_c([\d.]+)\.out$")
be_ae = scan(glob.glob(f"{ref}/Be/Be_c2400_a*_c*.out"), r"_a([\d.]+)_c([\d.]+)\.out$")

for name, fcr, aer in (("Li bcc", li_fc, li_ae), ("Be hcp", be_fc, be_ae)):
    print(f"# {name}: geometry, E^EXX (Ha), E_c frozen core / all electrons (Ha), core correlation E_c(all)-E_c(frozen) (meV), total E frozen core / all electrons (Ha)")
    for g in sorted(fcr):
        line = " ".join(f"{x:.3f}" for x in g) + f"  {fcr[g]['exx']:.10f}  {fcr[g]['ec']:.10f}"
        if g in aer:
            line += f"  {aer[g]['ec']:.10f}  {(aer[g]['ec'] - fcr[g]['ec']) * HA_EV * 1000:9.2f}  {fcr[g]['tot']:.10f}  {aer[g]['tot']:.10f}"
        print(line)
    print(f"# {name}: {len(fcr)} frozen-core points, {len(aer)} all-electron points")

if len(li_fc) >= 5:
    print("Li frozen core:   a0 %.4f Å, B0 %.1f GPa, fit rms %.3f meV" % li_a0_b0(li_fc))
if len(li_ae) >= 5:
    print("Li all electrons: a0 %.4f Å, B0 %.1f GPa, fit rms %.3f meV" % li_a0_b0(li_ae))
if len(be_fc) == 9:
    print("Be frozen core:   a0 %.4f Å, c0 %.4f Å, fit rms %.3f meV" % be_a0_c0(be_fc))
if len(be_ae) == 9:
    print("Be all electrons: a0 %.4f Å, c0 %.4f Å, fit rms %.3f meV" % be_a0_c0(be_ae))
