"""
Etap 2, krok 2: testy krytyczne wyniku M2.

Test 1, wrażliwość: jak R_j zmienia się, gdy zmienimy założenia, których nie
         znamy dokładnie (prędkość strumienia przy płycie, współczynnik r_bl)?
Test 2, skalowanie γ^(−1/4): dopasowujemy R = k·Q^(3/4) osobno do każdej
         cieczy i porównujemy stosunek k_SDBS/k_woda z przewidywaniem
         (γ_woda/γ_SDBS)^(1/4)·(ν_woda/ν_SDBS)^(1/4).
"""
from pathlib import Path

import numpy as np

import watson
from watson import Ciecz, FilmWatsona, KRYTERIA

TU = Path(__file__).parent
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
sdbs = Ciecz("SDBS", 1000.0, 1.00e-6, 0.038)
d0 = 2e-3
K = KRYTERIA["K3: 1/We(C2) + 1/Fr² = 1"]

# ---------------- Test 1 ----------------
print("Test 1: wrażliwość R_j (woda, Q = 1 L/min, kryterium K3)")
F0 = FilmWatsona(1 / 6e4, d0, woda)
R0 = F0.promien_skoku(K)
print(f"  bazowo: R_j = {R0*1e3:.2f} mm (l = {np.cbrt(F0.l3)*1e3:.1f} mm)")
for opis, mnoznik_U, mnoznik_rbl in [("U_jet × 1,25 (np. przyspieszenie przez grawitację)", 1.25, 1.0),
                                     ("U_jet × 0,8", 0.8, 1.0),
                                     ("r_bl × 1,2", 1.0, 1.2),
                                     ("r_bl × 0,8", 1.0, 0.8)]:
    F = FilmWatsona(1 / 6e4, d0, woda)
    U_jet = 1 / 6e4 / (np.pi * d0**2 / 4) * mnoznik_U
    F.r_bl *= mnoznik_rbl
    F.l3 = F.A / U_jet - F.r_bl**3
    R = F.promien_skoku(K)
    print(f"  {opis:52s}: R_j = {R*1e3:.2f} mm ({(R/R0-1)*100:+.1f}%)")

# ---------------- Test 2 ----------------
dane = np.genfromtxt(TU / "dane" / "bhagat2018_fig3a.csv", delimiter=",",
                     names=True, dtype=None, encoding="utf-8")


def dopasuj_k(ciecz):
    sel = dane["ciecz"] == ciecz
    x, y = dane["Q_L_min"][sel] ** 0.75, dane["R_mm"][sel]
    k = np.sum(x * y) / np.sum(x * x)                    # najmniejsze kwadraty, prosta przez 0
    res = y - k * x
    sk = np.sqrt(np.sum(res**2) / (len(x) - 1) / np.sum(x * x))
    return k, sk, len(x)


kw, skw, nw = dopasuj_k("woda")
ks, sks, ns = dopasuj_k("SDBS")
stos = ks / kw
s_stos = stos * np.sqrt((skw / kw) ** 2 + (sks / ks) ** 2)
przew = (woda.gamma / sdbs.gamma) ** 0.25 * (woda.nu / sdbs.nu) ** 0.25
print("\nTest 2: stosunek R_SDBS / R_woda przy tym samym Q (dopasowanie R = k·Q^(3/4))")
print(f"  k_woda = {kw:.2f} ± {skw:.2f} (n = {nw}),  k_SDBS = {ks:.2f} ± {sks:.2f} (n = {ns})")
print(f"  pomiar: {stos:.3f} ± {s_stos:.3f}   |   przewidywanie γ^(−1/4) przy γ_SDBS = 38 mN/m: {przew:.3f}")
gamma_impl = woda.gamma / (stos**4 * (sdbs.nu / woda.nu))
print(f"  γ_SDBS, przy którym skalowanie dałoby zmierzony stosunek: {gamma_impl*1e3:.1f} mN/m "
      f"(przedział 1σ: {woda.gamma/((stos+s_stos)**4)*1e3:.1f}–{woda.gamma/((stos-s_stos)**4)*1e3:.1f} mN/m)")
