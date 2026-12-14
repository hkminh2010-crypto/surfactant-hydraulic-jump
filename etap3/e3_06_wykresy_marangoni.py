"""
Etap 3b, skrypt 3: wykresy.
 1) R_j/R_eq(Da): z Marangonim (oba warunki na końcu) vs ten sam film bez Marangoniego.
 2) γ_min przed skokiem i ruchliwość powierzchni u_s/(1,5ū) w funkcji Da.
 3) Profile θ, γ, u_s/(1,5ū) dla θ_eq = 0,5 przy kilku Da (z i bez Marangoniego).
Dane mapy: dane/e3_04_mapa.npz (z e3_04).
"""
import warnings
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from watson import Ciecz
from marangoni import FilmMarangoni, L_REF

warnings.filterwarnings("ignore", category=RuntimeWarning)
KAT = Path(__file__).parent
d = np.load(KAT / "dane" / "e3_04_mapa.npz")
Da = d["Da"]
kol = {0.5: "#1f77b4", 0.9: "#ff7f0e", 0.99: "#2ca02c"}
# Punkty, w których przed skokiem γ < 10 mN/m, NIE są rysowane na wykresie R_j:
# to ekstrapolacja równania Szyszkowskiego daleko poza dane (γ_eq = 38 mN/m).
# Próg 10 mN/m to NASZA umowna granica do rysowania, a nie wartość z literatury.
PROG = 0.010
for te in (0.5, 0.9, 0.99):
    for war in ("swobodny", "rownowaga"):
        zle = ~(d[f"{te}_{war}_gmin"] >= PROG)
        d = dict(d) if not isinstance(d, dict) else d
        d[f"{te}_{war}_R"] = np.where(zle, np.nan, d[f"{te}_{war}_R"])

# ---------------------------------------------------------------- 1 i 2
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
for te in (0.5, 0.9, 0.99):
    ax[0].semilogx(Da, d[f"{te}_swobodny_R"], "-o", ms=3, c=kol[te], label=f"θ_eq={te}: Marangoni")
    ax[0].semilogx(Da, d[f"{te}_rownowaga_R"], "--", c=kol[te], lw=1)
    ax[0].semilogx(Da, d[f"{te}_swobodny_bezM"], ":", c=kol[te], lw=2, label=f"θ_eq={te}: bez Marangoniego")
    ax[1].semilogx(Da, d[f"{te}_swobodny_gmin"] * 1e3, "-o", ms=3, c=kol[te], label=f"θ_eq={te}")
    ax[2].semilogx(Da, d[f"{te}_swobodny_mobil"], "-o", ms=3, c=kol[te], label=f"θ_eq={te}")
ax[0].axhline(1, c="k", lw=0.8)
ax[0].axhline(float(d["R0_Req"]), c="gray", ls=":")
ax[0].text(0.012, float(d["R0_Req"]) + 0.005, "czysta woda", color="gray")
ax[0].set(xlabel="Da = τ_film/τ_ads", ylabel="R_j / R_eq",
          title="Skok: ciągła = Marangoni (koniec swobodny),\nprzerywana = Marangoni (θ=θ_eq w R), kropki = bez Marangoniego")
ax[0].legend(fontsize=7, ncol=2)
ax[1].axhline(38, c="gray", ls="--")
ax[1].text(0.012, 39, "γ_eq = 38 mN/m (tensjometr)", color="gray")
ax[1].set(xlabel="Da", ylabel="γ_min przed skokiem [mN/m]", ylim=(0, 75),
          title="Najniższe napięcie na drodze do skoku\n(poniżej γ_eq = ekstrapolacja równania stanu!)")
ax[2].axhline(1, c="k", lw=0.8)
ax[2].set(xlabel="Da", ylabel="min u_s / (1,5 ū)",
          title="Ruchliwość powierzchni (1 = swobodna, 0 = sztywna)")
for a in ax[1:]:
    a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(KAT / "wykresy" / "e3_06_mapa_marangoni.png", dpi=130)

# ---------------------------------------------------------------- 3 profile
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
M = FilmMarangoni(1.0e-3 / 60, 2.0e-3, woda, 0.038, 0.5)
fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
s, R = None, None
cele = [3.16, 1.0, 0.316]
barwy = {3.16: "#d62728", 1.0: "#ff7f0e", 0.316: "#1f77b4"}
sciezka = np.concatenate([np.geomspace(100, 3.16, 12), np.geomspace(3.16, 1.0, 6)[1:],
                          np.geomspace(1.0, 0.316, 6)[1:]])
for D in sciezka:
    R, s = M.promien_skoku(D, R_start=R, zgadniecie=s)
    trafione = [c for c in cele if abs(D - c) / c < 1e-9]
    if not trafione:
        continue
    c = barwy[trafione[0]]
    r = np.linspace(M.r_bl, R, 600)
    Y = s.sol(r / L_REF)
    us, ub, h = M.pola(r, Y[0] * M.q * M.U0, Y[1], Y[2] * L_REF * M.U0)
    ax[0].plot(r * 1e3, -np.expm1(-Y[1]), c=c, label=f"Da={D:.3g} Marangoni")
    ax[1].plot(r * 1e3, (M.g0 - M.nRTG * Y[1]) * 1e3, c=c)
    ax[1].plot(R * 1e3, (M.g0 - M.nRTG * Y[1][-1]) * 1e3, "o", c=c)
    ax[2].plot(r * 1e3, us / (1.5 * ub), c=c)
    Rb, sb = M.bez_marangoniego(D, zwroc=True)
    rb = np.linspace(M.r_bl, Rb, 600)
    ax[0].plot(rb * 1e3, sb.sol(rb)[0], ":", c=c, lw=2, label=f"Da={D:.3g} bez")
    ax[1].plot(rb * 1e3, M.gamma(sb.sol(rb)[0]) * 1e3, ":", c=c, lw=2)
    ax[1].plot(Rb * 1e3, M.gamma(sb.sol(Rb)[0]) * 1e3, "s", mfc="none", c=c)
ax[0].axhline(0.5, c="gray", ls="--")
ax[0].set(xlabel="r [mm]", ylabel="θ", title="Pokrycie (θ_eq = 0,5); ciągła: z Marangonim")
ax[0].legend(fontsize=7)
ax[1].axhline(38, c="gray", ls="--")
ax[1].set(xlabel="r [mm]", ylabel="γ [mN/m]", title="Napięcie; ● skok z M., □ skok bez M.")
ax[2].set(xlabel="r [mm]", ylabel="u_s / (1,5 ū)", title="Ruchliwość powierzchni (tylko z Marangonim)")
fig.tight_layout()
fig.savefig(KAT / "wykresy" / "e3_06_profile_marangoni.png", dpi=130)
print("zapisano wykresy")
