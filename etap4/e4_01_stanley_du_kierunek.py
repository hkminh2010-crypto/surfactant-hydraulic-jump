"""
Etap 4, krok 1: czy model potrafi wyjaśnić KIERUNEK przesunięcia skoku
u Stanleya i Du (2012, IPCSIT 33, rys. 3, s. 11)?

Warunki z pracy (s. 10–11, sprawdzone w PDF):
  rura d = 7,2 mm, wylot 11 cm nad płytą, Re < 8000, skok ok. 3 cm
  przy stałym Q; płyn do naczyń dodawany co 5 mL (stężenie w mL/L).
Pracy NIE podają: Q, γ roztworów, składu płynu, temperatury.

Liczymy:
  1) jakie Q daje R ≈ 3 cm dla czystej wody (K1 i r. 9 Bhagata z grawitacją),
  2) jak R zmienia się, gdy γ maleje (model równowagowy = surfaktant „szybki”),
  3) udział grawitacji w kryterium (1/We vs 1/Fr²).
Wartości γ < 72 mN/m to SKAN, a nie dane (płyn do naczyń nieznany).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).parents[1] / "etap2"))
import watson as W

TU = Path(__file__).parent
d_rura, H_spadku, R_cel = 7.2e-3, 0.11, 0.030
woda = W.Ciecz("woda", 998.0, 1.0e-6, 0.072)


def d_uderzenia(Q):
    """Strumień przyspiesza w spadku 11 cm i się zwęża (zachowanie masy, bez lepkości)."""
    v0 = Q / (np.pi * d_rura**2 / 4)
    v1 = np.sqrt(v0**2 + 2 * W.g * H_spadku)
    return d_rura * np.sqrt(v0 / v1)


def R_K1(Q, ciecz):
    return W.FilmWatsona(Q, d_uderzenia(Q), ciecz).promien_skoku(W.KRYTERIA["K1: We(ū) = 1"])


def R_B9(Q, ciecz):
    return W.promien_skoku_bhagat9(Q, d_uderzenia(Q), ciecz)[0]


wyniki = []
for nazwa, fun in [("K1 (bez grawitacji)", R_K1), ("B9 (z grawitacją)", R_B9)]:
    Q = brentq(lambda q: fun(q, woda) - R_cel, 2e-6, 2e-4, xtol=1e-10)
    d1 = d_uderzenia(Q)
    Re_rura = 4 * Q / (np.pi * d_rura * woda.nu)
    F = W.FilmWatsona(Q, d1, woda)
    We, Fr2 = F.We_C2(R_cel), F.Fr2_C2(R_cel)
    print(f"\n{nazwa}: Q = {Q*6e4:.2f} L/min, Re(rura) = {Re_rura:.0f}, d przy uderzeniu = {d1*1e3:.2f} mm")
    print(f"  przy r = 3 cm: h = {F.h(R_cel)*1e6:.0f} µm, 1/We = {1/We:.2f}, 1/Fr² = {1/Fr2:.3f}")
    print("  γ [mN/m]   R [mm]   R/R(72)")
    for gam in [72, 60, 50, 40, 35, 30, 25]:
        c = W.Ciecz("roztwor", 998.0, 1.0e-6, gam * 1e-3)
        R = fun(Q, c)
        wyniki.append((nazwa, gam, R))
        print(f"  {gam:7.0f}   {R*1e3:6.2f}   {R/R_cel:6.3f}")
