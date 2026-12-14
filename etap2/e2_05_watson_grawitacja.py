"""
Etap 2, krok 5: klasyczne kryterium grawitacyjne (Watson 1964) w wersji
Busha i Aristoffa (2003), r. (2.11), s. 233 (sprawdzone w PDF):

  R g H² a²/Q² · (1 + 2/Bo) + a²/(2π² R H) = 0,01676 · [ (R/a)³ Re⁻¹ + 0,1826 ]⁻¹
  a = promień strumienia, Re = Q/(aν), Bo = ρ g R ΔH / σ  (ΔH ≈ H, bo H ≫ h)

Bez poprawki od napięcia (Bo → ∞) to oryginalny wynik Watsona.
Wymaga głębokości za skokiem H. Mamy ją tylko dla zbioru B:
Mallik i in. (2026), s. 18: „the downstream liquid depth used in the
experiments” = 3 mm. Wrażliwość sprawdzamy dla H = 2,5–3,5 mm.
"""
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import watson as W

TU = Path(__file__).parent
d0 = 3e-3
a = d0 / 2
ciecze = {"W2P95_5": W.Ciecz("W2P 95/5", 989.0, 1.13e-6, 0.0496),
          "WG8_7": W.Ciecz("WG 8/7", 1132.0, 6e-6, 0.067)}
dane = np.genfromtxt(TU / "dane" / "mallik2026_fig13b.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")


def R_watson(Q, ciecz, H, z_napieciem):
    Re = Q / (a * ciecz.nu)

    def F(R):
        lewa = R * W.g * H**2 * a**2 / Q**2
        if z_napieciem:
            lewa *= 1 + 2 * ciecz.gamma / (ciecz.rho * W.g * R * H)
        lewa += a**2 / (2 * np.pi**2 * R * H)
        prawa = 0.01676 / ((R / a) ** 3 / Re + 0.1826)
        return lewa - prawa
    return brentq(F, 1e-3, 0.5)


print(f"{'wariant':38s} {'H [mm]':>6s} {'ciecz':8s} {'śr.|błąd|':>9s} {'ze znakiem':>10s}")
for z_nap, nazwa in [(False, "Watson 1964 (sama grawitacja)"), (True, "Bush i Aristoff 2003 (+ napięcie)")]:
    for H in (2.5e-3, 3.0e-3, 3.5e-3):
        for cn, ciecz in ciecze.items():
            sel = dane["ciecz"] == cn
            Qs, Rs = dane["Q_L_min"][sel], dane["R_mm"][sel]
            Rm = np.array([R_watson(q / 6e4, ciecz, H, z_nap) * 1e3 for q in Qs])
            bl = (Rm - Rs) / Rs
            print(f"{nazwa:38s} {H*1e3:6.1f} {cn:8s} {np.mean(np.abs(bl))*100:8.1f}% {np.mean(bl)*100:+9.1f}%")
