"""
Etap 3a, skrypt 2: jak promień skoku zależy od liczby Damköhlera.

Przypadek przykładowy (jak w etapie 1–2): woda + surfaktant, Q = 1 L/min,
d₀ = 2 mm, γ0 = 72 mN/m, γ_eq = 38 mN/m (SDBS, Bhagat 2018 tab. 1).
θ_eq NIE jest znane z literatury dla tego roztworu → skanujemy 0,5 / 0,9 / 0,99.
θ_in (pokrycie powierzchni strumienia przy uderzeniu) też nieznane →
dwa skrajne przypadki: 0 (świeża powierzchnia) i θ_eq (strumień „stary").

Wykres 1: profile θ(r), γ(r) i r·U_s(r) (odpowiedź na pytanie B z etapu 1).
Wykres 2: R_j/R_eq w funkcji Da (K1 linia ciągła, K2 przerywana).
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from watson import Ciecz
from surfaktant import FilmZSurfaktantem

WYK = Path(__file__).parent / "wykresy"
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0, GAMMA_EQ = 1.0e-3 / 60, 2.0e-3, 0.038

# ---------------------------------------------------------------- wykres 1
M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, 0.9, theta_in=0.0)
r = np.linspace(M.a, 0.045, 800)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
ax[0].plot(r * 1e3, r * M.U_s(r) * 1e3, "k")
ax[0].axvline(M.F.r_bl * 1e3, ls=":", c="gray")
ax[0].axvline(M.R_eq["K1"] * 1e3, ls="--", c="gray")
ax[0].set(xlabel="r [mm]", ylabel="r·U_s [mm·m/s]",
          title="Strumień „powierzchni”: rośnie = rozciąganie,\nmaleje = ściskanie")
ax[0].text(M.F.r_bl * 1e3 + 0.5, 5, "r_bl", color="gray")
ax[0].text(M.R_eq["K1"] * 1e3 + 0.5, 5, "R_eq", color="gray")
for Da, kol in zip([0.1, 1, 10, 100], ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]):
    R, th = M.promien_skoku(Da, zwroc_theta=True)
    t = th(r)
    with np.errstate(invalid="ignore", divide="ignore"):
        gam = np.where(t < 1, M.gamma(np.minimum(t, 0.999999)), np.nan)
    gam[gam <= 0] = np.nan                        # poza zakresem modelu: nie rysujemy
    ax[1].plot(r * 1e3, t, c=kol, label=f"Da = {Da:g}")
    ax[2].plot(r * 1e3, gam * 1e3, c=kol)
    if np.isfinite(R):
        ax[2].plot(R * 1e3, float(M.gamma(th(R))) * 1e3, "o", c=kol)
ax[1].axhline(0.9, ls="--", c="gray"); ax[1].axhline(1.0, c="k", lw=0.8)
ax[1].set(xlabel="r [mm]", ylabel="θ = Γ/Γ∞", ylim=(0, 1.15),
          title="Pokrycie powierzchni (θ_eq = 0,9; θ_in = 0)")
ax[1].legend()
ax[2].axhline(38, ls="--", c="gray")
ax[2].set(xlabel="r [mm]", ylabel="γ [mN/m]", ylim=(0, 75), title="Napięcie lokalne; kropka = skok (K1)\n(przerwa: θ≥1 lub γ≤0 – model poza zakresem)")
fig.tight_layout()
fig.savefig(WYK / "e3_02_profile.png", dpi=130)

# ---------------------------------------------------------------- wykres 2
Da_s = np.logspace(-2, 3, 31)
fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
tabela = {}
for ax_, th_in_mode in zip(axs, ["0", "eq"]):
    for th_eq, kol in zip([0.5, 0.9, 0.99], ["#1f77b4", "#ff7f0e", "#2ca02c"]):
        M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, th_eq,
                              theta_in=0.0 if th_in_mode == "0" else th_eq)
        for kryt, ls in (("K1", "-"), ("K2", "--")):
            R, gmin = [], []
            for Da in Da_s:
                R.append(M.promien_skoku(Da, kryt) / M.R_eq[kryt])
                gmin.append(M.gamma_min)
            R, gmin = np.array(R), np.array(gmin)
            ax_.semilogx(Da_s, R, ls, c=kol,
                         label=f"θ_eq = {th_eq}" if kryt == "K1" else None)
            if kryt == "K1":    # krzyżyk: na drodze do skoku γ < γ_eq (powierzchnia ściśnięta)
                zs = gmin < 0.99 * GAMMA_EQ
                ax_.semilogx(Da_s[zs], R[zs], "x", c=kol, ms=5)
            tabela[(th_in_mode, th_eq, kryt)] = R
            tabela[(th_in_mode, th_eq, kryt + "_gmin")] = gmin
    R0 = M._R_stale_gamma(woda.gamma, "K1") / M.R_eq["K1"]
    ax_.axhline(1, c="k", lw=0.8)
    ax_.axhline(R0, c="gray", ls=":")
    ax_.text(0.012, R0 + 0.005, "czysta woda (γ0)", color="gray")
    ax_.text(0.012, 1.005, "równowaga (γ_eq)")
    ax_.set(xlabel="Da = τ_film / τ_ads",
            title=f"θ_in = {'0 (świeża powierzchnia)' if th_in_mode == '0' else 'θ_eq (strumień w równowadze)'}")
    ax_.legend(loc="lower right", title="K1 ciągła, K2 przerywana\n× : γ_min < γ_eq przed skokiem\nprzerwa: θ≥1 lub γ≤0 (model poza zakresem)", fontsize=8, title_fontsize=8)
axs[0].set_ylabel("R_j / R_eq")
fig.tight_layout()
fig.savefig(WYK / "e3_02_mapa_Da.png", dpi=130)

# ---------------------------------------------------------------- liczby
print(f"R_eq(K1) = {M.R_eq['K1']*1e3:.2f} mm, R_0/R_eq = {R0:.4f}, τ_film = {M.tau_film()*1e3:.2f} ms")
print("\nR_j/R_eq (K1); NaN = θ ≥ 1 przed skokiem (Langmuir poza zakresem)")
wybrane = [0.01, 0.1, 0.3, 1, 3, 10, 100, 1000]
idx = [int(np.argmin(abs(Da_s - x))) for x in wybrane]
print("θ_in  θ_eq  | " + "  ".join(f"Da={Da_s[i]:<6.3g}" for i in idx))
for (m, te, k), R in tabela.items():
    if k == "K1":
        print(f"{m:>4}  {te:<5} | " + "  ".join(f"{R[i]:9.4f}" for i in idx))
        g = tabela[(m, te, "K1_gmin")]
        print(f"{'':>4}  {'γmin':<5} | " + "  ".join(f"{g[i]*1e3:7.1f}mN" for i in idx))
for (m, te, k), R in tabela.items():
    if k == "K1":
        ok = ~np.isnan(R)
        i = np.nanargmax(R)
        print(f"θ_in={m:>2}, θ_eq={te}: max R_j/R_eq = {R[i]:.4f} przy Da = {Da_s[i]:.3g}; "
              f"NaN dla Da ∈ {Da_s[~ok].min() if (~ok).any() else '-'} … "
              f"{Da_s[~ok].max() if (~ok).any() else '-'}")
