"""Etap 4, krok 2: wykres – dane Stanleya i Du (rys. 3, odczyt ręczny) obok
odpowiedzi modelu na spadek γ (e4_01). Osi nie da się połączyć, bo γ(c) płynu
do naczyń nie jest znane – dlatego dwa osobne panele."""
from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

TU = Path(__file__).parent
d = np.genfromtxt(TU / "stanley_du_rys3_rj.csv", delimiter=",", skip_header=3)
txt = (TU / "wykresy" / "e4_01_wynik.txt").read_text()
bloki = txt.split("\n\n")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(d[:, 0], d[:, 1], "s", color="tab:red", label="r_j (odczyt z rys. 3)")
ax[0].axvspan(0, 0.5, color="0.9", label="woda: dane „niepewne” wg autorów")
ax[0].set(xlabel="płyn do naczyń [mL/L]", ylabel="r_j [cm]", ylim=(2.4, 3.2),
          title="Stanley i Du 2012, rys. 3 (stałe Q)")
ax[0].legend(fontsize=8)
for blok, styl in zip([b for b in bloki if "L/min" in b], ["-o", "--s"]):
    nazwa = blok.strip().splitlines()[0].split(":")[0]
    pary = re.findall(r"^\s+(\d+)\s+([\d.]+)\s+([\d.]+)$", blok, re.M)
    g = [float(p[0]) for p in pary]; R = [float(p[2]) for p in pary]
    ax[1].plot(g, R, styl, label=nazwa)
ax[1].axhspan(1.0, 3.0 / 2.65, color="tab:red", alpha=0.15, label="wzrost w danych od 0,66 do 4,4 mL/L (+13%)")
ax[1].invert_xaxis()
ax[1].set(xlabel="γ_eq [mN/m] (SKAN, nie dane)", ylabel="R / R(woda)",
          title="Model równowagowy (szybki surfaktant), ich geometria")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(TU / "wykresy" / "e4_02_stanley_du.png", dpi=150)
