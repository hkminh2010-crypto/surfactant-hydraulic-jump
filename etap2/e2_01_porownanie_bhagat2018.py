"""
Etap 2, krok 1: model bazowy v1 (film Watsona + kryterium Webera) kontra
pomiary Bhagata i in. (2018), rys. 3(a), odczytane w e2_00.

Bez dopasowywania: stałe z profilu Watsona, własności cieczy z tabeli 1
(Bhagat i in. 2018, arXiv v1, s. 4), dysza d₀ = 2 mm (s. 4).
Kryterium M2 (plan.md, ustalone przed porównaniem): średni |błąd względny| < 10%
dla każdej cieczy.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from watson import Ciecz, FilmWatsona, KRYTERIA

TU = Path(__file__).parent
(TU / "wykresy").mkdir(exist_ok=True)

CIECZE = {   # tabela 1, Bhagat i in. 2018 (ν w cS → m²/s)
    "woda": Ciecz("woda", 1000.0, 1.002e-6, 0.072),
    "WP95_5": Ciecz("WP95/5", 989.0, 1.274e-6, 0.0425),
    "SDBS": Ciecz("SDBS", 1000.0, 1.00e-6, 0.038),
}
d0 = 2e-3

dane = np.genfromtxt(TU / "dane" / "bhagat2018_fig3a.csv", delimiter=",",
                     names=True, dtype=None, encoding="utf-8")

print(f"{'kryterium':28s} {'ciecz':7s} {'śr.|błąd|':>9s} {'maks.':>7s} {'M2?':>4s}")
wyniki = {}
for kname, kryt in KRYTERIA.items():
    for cname, ciecz in CIECZE.items():
        sel = dane["ciecz"] == cname
        Qs, Rs = dane["Q_L_min"][sel], dane["R_mm"][sel]
        Rm = np.array([FilmWatsona(q / 6e4, d0, ciecz).promien_skoku(kryt) * 1e3 for q in Qs])
        bl = (Rm - Rs) / Rs
        wyniki[(kname, cname)] = (Qs, Rs, Rm, bl)
        print(f"{kname:28s} {cname:7s} {np.mean(np.abs(bl))*100:8.1f}% "
              f"{np.max(np.abs(bl))*100:6.1f}% {'TAK' if np.mean(np.abs(bl)) < 0.10 else 'NIE':>4s}"
              f"   (średni błąd ze znakiem {np.mean(bl)*100:+.1f}%)")

# ---------------------------------------------------------------------------
# Wykres: dane vs model (kryterium K2 i K1)
# ---------------------------------------------------------------------------
kolory = {"woda": "#d62728", "WP95_5": "#222222", "SDBS": "#4c5d7a"}
znaczniki = {"woda": "o", "WP95_5": "^", "SDBS": "D"}
Qg = np.linspace(0.45, 1.35, 60)
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
for ax, kname in zip(axs, ["K1: We(ū) = 1", "K3: 1/We(C2) + 1/Fr² = 1"]):
    for cname, ciecz in CIECZE.items():
        Qs, Rs, Rm, bl = wyniki[(kname, cname)]
        ax.plot(Qs, Rs, znaczniki[cname], color=kolory[cname], ms=7,
                label=f"{ciecz.nazwa}: pomiar (Bhagat i in. 2018)")
        Rline = [FilmWatsona(q / 6e4, d0, ciecz).promien_skoku(KRYTERIA[kname]) * 1e3 for q in Qg]
        ax.plot(Qg, Rline, "-", color=kolory[cname], lw=1.6,
                label=f"{ciecz.nazwa}: model, śr. błąd {np.mean(np.abs(bl))*100:.0f}%")
    ax.set_title(f"Model bazowy v1, kryterium {kname}", fontsize=10)
    ax.set_xlabel("Q [L/min]")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
axs[0].set_ylabel("R_j [mm]")
fig.tight_layout()
fig.savefig(TU / "wykresy" / "e2_01_model_vs_bhagat2018.png", dpi=150)
print(f"\nzapisano {TU / 'wykresy' / 'e2_01_model_vs_bhagat2018.png'}")

# Szczegóły punkt po punkcie dla K3
print("\nSzczegóły (K3):  ciecz, Q [L/min], R pomiar [mm], R model [mm], błąd")
for cname in CIECZE:
    Qs, Rs, Rm, bl = wyniki[("K3: 1/We(C2) + 1/Fr² = 1", cname)]
    for q, a, b, e in zip(Qs, Rs, Rm, bl):
        print(f"  {cname:7s} {q:.3f}  {a:6.2f}  {b:6.2f}  {e*100:+6.1f}%")
