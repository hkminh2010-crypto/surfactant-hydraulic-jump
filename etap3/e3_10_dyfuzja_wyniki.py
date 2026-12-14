"""
Etap 3, skrypt 10: model dyfuzyjny – wyniki.

SDS (parametry: Γ∞ = 3,9 µmol/m² [Rubio i in. 2026, s. 10 / Tajima 1970],
     K = 0,644 m³/mol i n = 2 [własne dopasowanie e3_08 do rys. 5a],
     D = 5e-10 m²/s [Pierre i in. 2022, s. 4 / Kinoshita i in. 2017]):
     c = 0,1 … 8 mM (poniżej CMC = 8,1 mM), Q = 0,5 / 1,0 / 1,3 L/min, d₀ = 2 mm.
Triton X-100 (Γ∞ = 3,03 µmol/m², K = L_d/Γ∞ = 1264 m³/mol, n = 1 [Rubio i in. 2026, s. 10]):
     D NIEZNANE (brak zweryfikowanego źródła) → SKAN D = 1e-10, 3e-10, 1e-9 m²/s.
     To nie są dane, tylko „co by było, gdyby".
Bez Marangoniego (film Watsona); spójność sprawdzamy stosunkiem τ_M/τ_w (jak e3_03).
"""
import warnings
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from watson import Ciecz, c as cW
from dyfuzja import FilmDyfuzja

warnings.filterwarnings("ignore", category=RuntimeWarning)
KAT = Path(__file__).parent
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
d0 = 2e-3
mu = woda.rho * woda.nu


def marangoni_S(M):
    """max |dγ/dr| / (μ c U/h) od r_bl do skoku."""
    F = M.F
    ts = np.linspace(M.czas_przelotu(F.r_bl), M.t_skok, 3000)
    Y = M.sol.sol(ts)
    r, g = Y[0], M.gamma_cs(Y[1] * M.c_b)
    dg = np.gradient(g, r)
    return float(np.max(np.abs(dg) / (mu * cW * F.U(r) / F.h(r))))


def przebieg(c_list, Q_Lmin, Gi, K, D, n, th_in):
    out = []
    for cb in c_list:
        M = FilmDyfuzja(Q_Lmin * 1e-3 / 60, d0, woda, cb, Gi, K, D, n=n, theta_in=th_in, N=160)
        R = M.promien_skoku()
        out.append(dict(c=cb, R=R, Req=M.R_eq, R0=M.R_0, th=M.theta_skok / M.th_eq,
                        zub=M.glebokosc_zubozenia, h=M.h_skok, S=marangoni_S(M),
                        tdyf=(M.Gamma(cb) / cb) ** 2 / D, tf=M.tau_film))
    return out


# ------------------------------------------------------------------ SDS
c_sds = np.geomspace(0.1, 8.0, 14)
wyn = {}
for Ql in (0.5, 1.0, 1.3):
    for th in (0, "eq"):
        wyn[(Ql, th)] = przebieg(c_sds, Ql, 3.9e-6, 0.644, 5e-10, 2.0, th)

print("SDS, Q = 1 L/min. R_j/R_eq; θ_s/θ_eq przy skoku; głębokość zubożenia / h; τ_M/τ_w")
print(f"{'c [mM]':>7} {'R_0/R_eq':>8} {'θin=0':>8} {'θin=eq':>8} {'θ_s/θ_eq':>9} "
      f"{'zub[µm]':>8} {'h[µm]':>6} {'τ_M/τ_w':>8} {'t_dyf/τ_film':>12}")
for a, b in zip(wyn[(1.0, 0)], wyn[(1.0, "eq")]):
    print(f"{a['c']:7.3g} {a['R0']/a['Req']:8.4f} {a['R']/a['Req']:8.4f} {b['R']/b['Req']:8.4f} "
          f"{a['th']:9.3f} {a['zub']*1e6:8.2f} {a['h']*1e6:6.0f} {a['S']:8.3f} {a['tdyf']/a['tf']:12.3g}")

# ------------------------------------------------------------------ Triton (skan D)
c_tri = np.geomspace(0.005, 0.24, 12)
wyn_t = {Dd: przebieg(c_tri, 1.0, 3.03e-6, 3.83e-3 / 3.03e-6, Dd, 1.0, 0) for Dd in (1e-10, 3e-10, 1e-9)}
print("\nTriton X-100 (SKAN D, nie dane), Q = 1 L/min, θ_in = 0: R_j/R_eq")
print(f"{'c [mM]':>7} {'R_0/R_eq':>8} " + " ".join(f"{'D='+format(Dd,'.0e'):>10}" for Dd in wyn_t)
      + f" {'zub/h (D=1e-9)':>15} {'τ_M/τ_w':>8}")
for i, cb in enumerate(c_tri):
    w = [wyn_t[Dd][i] for Dd in wyn_t]
    print(f"{cb:7.3g} {w[0]['R0']/w[0]['Req']:8.4f} " + " ".join(f"{x['R']/x['Req']:10.4f}" for x in w)
          + f" {w[-1]['zub']/w[-1]['h']:15.3f} {w[-1]['S']:8.3f}")

# ------------------------------------------------------------------ wykresy
fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
kol = {0.5: "#1f77b4", 1.0: "#ff7f0e", 1.3: "#2ca02c"}
for (Ql, th), w in wyn.items():
    c_ = [x["c"] for x in w]
    ax[0].semilogx(c_, [x["R"] / x["Req"] for x in w], "-" if th == 0 else "--", c=kol[Ql],
                   marker="o" if th == 0 else None, ms=3,
                   label=f"Q = {Ql} L/min, θ_in = {'0' if th == 0 else 'θ_eq'}")
    if th == 0:
        ax[0].semilogx(c_, [x["R0"] / x["Req"] for x in w], ":", c=kol[Ql], lw=1)
        ax[1].semilogx(c_, [x["R"] * 1e3 for x in w], "o-", c=kol[Ql], ms=3, label=f"model, Q = {Ql}")
        ax[1].semilogx(c_, [x["Req"] * 1e3 for x in w], ":", c=kol[Ql], label=f"równowaga, Q = {Ql}")
ax[0].axhline(1, c="k", lw=0.8)
ax[0].set(xlabel="c SDS [mM]", ylabel="R_j / R_eq",
          title="SDS: dyfuzja vs równowaga\n(kropkowane: czysta woda R_0/R_eq)")
ax[0].legend(fontsize=7)
ax[1].set(xlabel="c SDS [mM]", ylabel="R_j [mm]", title="SDS: promień skoku (d₀ = 2 mm)")
ax[1].legend(fontsize=7)
for (Dd, w), kk in zip(wyn_t.items(), ["#9467bd", "#8c564b", "#e377c2"]):
    ax[2].semilogx([x["c"] for x in w], [x["R"] / x["Req"] for x in w], "o-", ms=3, c=kk,
                   label=f"D = {Dd:.0e} m²/s (skan)")
ax[2].semilogx(c_tri, [x["R0"] / x["Req"] for x in wyn_t[1e-9]], "k:", label="czysta woda")
ax[2].axhline(1, c="k", lw=0.8)
ax[2].set(xlabel="c Triton X-100 [mM]", ylabel="R_j / R_eq",
          title="Triton X-100: SKAN D (D nieznane!)")
ax[2].legend(fontsize=7)
fig.tight_layout()
fig.savefig(KAT / "wykresy" / "e3_10_dyfuzja.png", dpi=130)
