"""
Etap 3c, uzupełnienie: Triton X-100 ze ZWERYFIKOWANYMI wartościami D
oraz te same obliczenia w warunkach Stanleya i Du (2012).

D Tritonu (sprawdzone w PDF 2026-12-11, oba cytaty WTÓRNE):
  2,6e-10 m²/s – Quetzeri-Santiago i in. 2021, arXiv 2105.12361v1, s. 9
                 (za Bobylev i in. 2019 i Ferri & Stebe 2000); tam też
                 Γ∞ = 2,9e-6 mol/m², K = 1,5e3 m³/mol
  4e-10 m²/s   – Ritacco, Langevin, Diamant, Andelman 2010, arXiv 1008.1230v2, s. 3
                 („4 × 10⁻⁶ cm²/s”, bez podanego źródła; użyte do kalibracji aparatu MBP)
Zestaw A: Γ∞, K z Rubio i in. 2026 (s. 10); zestaw B: Γ∞, K z Quetzeri-Santiago i in.
Warunki: (1) Bhagat: Q = 1 L/min, d₀ = 2 mm; (2) Stanley i Du: Q ≈ 1,35 L/min,
d przy uderzeniu ≈ 4,27 mm (z e4_01, kryterium B9 dla R(woda) = 3 cm).
"""
import warnings
import numpy as np
from watson import Ciecz
from dyfuzja import FilmDyfuzja

warnings.filterwarnings("ignore", category=RuntimeWarning)
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
warunki = {"Bhagat (1 L/min, 2 mm)": (1e-3 / 60, 2e-3),
           "Stanley-Du (1,35 L/min, 4,27 mm)": (1.35e-3 / 60, 4.27e-3)}
zestawy = {"A: Rubio (3,03e-6; 1264)": (3.03e-6, 1264.0),
           "B: Quetzeri (2,9e-6; 1500)": (2.9e-6, 1500.0)}

for wn, (Q, d0) in warunki.items():
    print(f"\n=== {wn} ===")
    print("Triton X-100, θ_in = 0 (świeża powierzchnia)")
    print(" zestaw                       D        c[mM]  R_j[mm] R_0[mm] R_eq[mm] R_j/R_eq R_j/R_0")
    for zn, (Gi, K) in zestawy.items():
        for D in (2.6e-10, 4e-10):
            for cb in (0.01, 0.03, 0.1, 0.24):
                M = FilmDyfuzja(Q, d0, woda, cb, Gi, K, D, n=1, theta_in=0, N=160)
                R = M.promien_skoku()
                print(f" {zn:28s} {D:.1e} {cb:6.2f} {R*1e3:8.2f} {M.R_0*1e3:7.2f} {M.R_eq*1e3:8.2f}"
                      f" {R/M.R_eq:8.4f} {R/M.R_0:7.4f}")
    print("SDS (Γ∞ 3,9e-6, K 0,644, n 2, D 5e-10), θ_in = 0")
    for cb in (0.5, 1.0, 2.0, 4.0, 8.0):
        M = FilmDyfuzja(Q, d0, woda, cb, 3.9e-6, 0.644, 5e-10, n=2, theta_in=0, N=160)
        R = M.promien_skoku()
        print(f"  c = {cb:4.1f} mM: R_j = {R*1e3:6.2f} mm, R_0 = {M.R_0*1e3:6.2f}, R_eq = {M.R_eq*1e3:6.2f},"
              f" R_j/R_eq = {R/M.R_eq:.4f}, R_j/R_0 = {R/M.R_0:.4f}")
