"""
Etap 2, krok 4: modele K1, K3 i r. (9) Bhagata na DWÓCH zbiorach danych.

Zbiór A: Bhagat i in. (2018), rys. 3(a), dysza 2 mm (woda, WP95/5, SDBS).
Zbiór B: Mallik i in. (2026), rys. 13(b), dysza 3 mm, ich własne pomiary
         (W2P 95/5, WG 8/7). Własności z ich tabeli 1 (s. 6).
         Uwaga: wartości R na wykresie wyglądają na zaokrąglone do 1 mm
         (np. 7,01; 10,01; 15,01), więc mają dodatkową niepewność ±0,5 mm.
Kryterium M2: średni |błąd| < 10% dla każdej cieczy (plan.md).
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import watson as W

TU = Path(__file__).parent

ZBIORY = {
    "A": dict(plik="bhagat2018_fig3a.csv", d0=2e-3, zrodlo="Bhagat i in. 2018", ciecze={
        "woda": W.Ciecz("woda", 1000.0, 1.002e-6, 0.072),
        "WP95_5": W.Ciecz("WP95/5", 989.0, 1.274e-6, 0.0425),
        "SDBS": W.Ciecz("SDBS", 1000.0, 1.00e-6, 0.038)}),
    "B": dict(plik="mallik2026_fig13b.csv", d0=3e-3, zrodlo="Mallik i in. 2026", ciecze={
        "W2P95_5": W.Ciecz("W2P 95/5", 989.0, 1.13e-6, 0.0496),
        "WG8_7": W.Ciecz("WG 8/7", 1132.0, 6e-6, 0.067)}),
}

MODELE = {
    "K1: We(ū)=1": lambda Q, d0, c: W.FilmWatsona(Q, d0, c).promien_skoku(W.KRYTERIA["K1: We(ū) = 1"]),
    "K3: 1/We+1/Fr²=1": lambda Q, d0, c: W.FilmWatsona(Q, d0, c).promien_skoku(W.KRYTERIA["K3: 1/We(C2) + 1/Fr² = 1"]),
    "B9: r. (9) Bhagata": lambda Q, d0, c: W.promien_skoku_bhagat9(Q, d0, c)[0],
}

# --- test zbieżności dla B9: wynik nie może zależeć od progu D_stop ---
woda = ZBIORY["A"]["ciecze"]["woda"]
for Ds in (1e-2, 1e-3, 1e-4):
    print(f"B9, woda, 1 L/min, D_stop = {Ds:g}: R_j = {W.promien_skoku_bhagat9(1/6e4, 2e-3, woda, D_stop=Ds)[0]*1e3:.3f} mm")

print(f"\n{'model':20s} {'zbiór':5s} {'ciecz':8s} {'śr.|błąd|':>9s} {'maks.':>6s} {'ze znakiem':>10s}  M2")
tabela = {}
for zn, Z in ZBIORY.items():
    dane = np.genfromtxt(TU / "dane" / Z["plik"], delimiter=",", names=True, dtype=None, encoding="utf-8")
    for mn, model in MODELE.items():
        for cn, ciecz in Z["ciecze"].items():
            sel = dane["ciecz"] == cn
            Qs, Rs = dane["Q_L_min"][sel], dane["R_mm"][sel]
            Rm = np.array([model(q / 6e4, Z["d0"], ciecz) * 1e3 for q in Qs])
            bl = (Rm - Rs) / Rs
            tabela[(mn, zn, cn)] = (Qs, Rs, bl)
            ok = np.mean(np.abs(bl)) < 0.10
            print(f"{mn:20s} {zn:5s} {cn:8s} {np.mean(np.abs(bl))*100:8.1f}% {np.max(np.abs(bl))*100:5.1f}% "
                  f"{np.mean(bl)*100:+9.1f}%  {'TAK' if ok else 'NIE'}")

# --- wykres: wszystkie ciecze, model B9 i K1 ---
fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.8))
kol = {"woda": "#d62728", "WP95_5": "#222222", "SDBS": "#4c5d7a", "W2P95_5": "#2ca02c", "WG8_7": "#ff7f0e"}
for ax, zn in zip(axs, ["A", "B"]):
    Z = ZBIORY[zn]
    dane = np.genfromtxt(TU / "dane" / Z["plik"], delimiter=",", names=True, dtype=None, encoding="utf-8")
    for cn, ciecz in Z["ciecze"].items():
        sel = dane["ciecz"] == cn
        ax.plot(dane["Q_L_min"][sel], dane["R_mm"][sel], "o", color=kol[cn], ms=7, label=f"{ciecz.nazwa}: pomiar")
        Qg = np.linspace(dane["Q_L_min"][sel].min() * 0.9, dane["Q_L_min"][sel].max() * 1.05, 40)
        ax.plot(Qg, [MODELE["B9: r. (9) Bhagata"](q / 6e4, Z["d0"], ciecz) * 1e3 for q in Qg], "-", color=kol[cn],
                label=f"{ciecz.nazwa}: r. (9)")
        ax.plot(Qg, [MODELE["K1: We(ū)=1"](q / 6e4, Z["d0"], ciecz) * 1e3 for q in Qg], ":", color=kol[cn],
                label=f"{ciecz.nazwa}: We(ū)=1")
    ax.set_title(f"Zbiór {zn}: {Z['zrodlo']} (dysza {Z['d0']*1e3:.0f} mm)", fontsize=10)
    ax.set_xlabel("Q [L/min]"); ax.set_ylabel("R_j [mm]")
    ax.grid(alpha=0.3); ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(TU / "wykresy" / "e2_04_dwa_zbiory.png", dpi=150)
print(f"\nzapisano {TU / 'wykresy' / 'e2_04_dwa_zbiory.png'}")
