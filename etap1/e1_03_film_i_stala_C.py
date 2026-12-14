"""
Etap 1, przykład 3: film Watsona h(r), U(r) i skąd biorą się różne stałe C
we wzorze R_j = C · (ρQ³ / νγ)^(1/4).

Rozwiązanie Watsona (wyprowadzenie w 02_profil_watsona.md):
    h² dU/dr = −(3/2) c² ν             (lepkość hamuje film)
    2π r h U C1 = Q                    (zachowanie masy)
=>  U(r) = Q² / (2π² C1² c² ν (r³ + l³)),     h(r) = π C1 c² ν (r³ + l³) / (Q r)

Porównanie z Watsonem w zapisie Stanleya i Du (2012, r. 2, s. 8):
    U = 27c_W² Q² / (8π⁴ ν (r³+l³)),   h = 2π² ν (r³+l³) / (3√3 Q r)
(sprawdzamy niżej, że to te same wzory).

Stała l: dopasowanie jak u Bhagata i in. (2018, arXiv v1, s. 4): w miejscu,
gdzie warstwa przyścienna obejmuje cały film, r_bl = 0,1833 d₀ Re^(1/3),
Re = 4Q/(π ν d₀), prędkość powierzchni = średnia prędkość strumienia.
(Pomijamy przyspieszenie strumienia przez grawitację; do poprawy w etapie 2.)

Kryterium skoku w tym programie: We = 1 (bez grawitacji). To NIE jest jeszcze
model z etapu 2, tylko sprawdzenie, skąd biorą się różne stałe C.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

TU = Path(__file__).parent
st = np.load(TU / "stale_watsona.npz")
c, C1, C2 = float(st["c"]), float(st["C1"]), float(st["C2"])

# ---------------------------------------------------------------------------
# Dane wejściowe: warunki jak w Bhagat i in. 2018 (arXiv v1, s. 4, tabela 1)
# ---------------------------------------------------------------------------
rho, nu, gamma = 1000.0, 1.002e-6, 0.072      # woda, tabela 1
d0 = 2e-3                                      # średnica dyszy, s. 4
Q = 1.0e-3 / 60                                # 1 L/min (zakres 0,49–2 L/min)

# --- l z warunku dopasowania ---
Re = 4 * Q / (np.pi * nu * d0)
r_bl = 0.1833 * d0 * Re ** (1 / 3)
U_jet = Q / (np.pi * d0**2 / 4)
A = Q**2 / (2 * np.pi**2 * C1**2 * c**2 * nu)  # U(r) = A / (r³ + l³)
l3 = A / U_jet - r_bl**3
print(f"Re = {Re:.0f}, r_bl = {r_bl*1e3:.2f} mm, U_jet = {U_jet:.2f} m/s, "
      f"l = {np.cbrt(l3)*1e3:.2f} mm")

U = lambda r: A / (r**3 + l3)
h = lambda r: np.pi * C1 * c**2 * nu * (r**3 + l3) / (Q * r)

# --- kontrola: te same wzory co u Watsona w zapisie Stanleya i Du ---
pref_U_nasz, pref_U_SD = 1 / (2 * np.pi**2 * C1**2 * c**2), 27 * c**2 / (8 * np.pi**4)
pref_h_nasz, pref_h_SD = np.pi * C1 * c**2, 2 * np.pi**2 / (3 * np.sqrt(3))
print(f"kontrola z Watsonem/Stanleyem-Du: U: {pref_U_nasz:.5f} vs {pref_U_SD:.5f}; "
      f"h: {pref_h_nasz:.4f} vs {pref_h_SD:.4f}")

# ---------------------------------------------------------------------------
# Trzy definicje liczby Webera -> trzy stałe C (granica r ≫ l)
# ---------------------------------------------------------------------------
# (a) prędkość średnia ū = C1·U:           We = ρ ū² h / γ
# (b) strumień pędu ρ∫u²dz = ρ C2 U² h:    We = C2 ρ U² h / γ
# (c) Bhagat i in. 2021, r. (3.2)–(3.4): U/r = c ν / h² (oszacowanie, nie
#     rozwiązanie Watsona) + We = C2 ρ U² h / γ
C_a = (1 / (4 * np.pi**3 * C1 * c**2)) ** 0.25
C_b = (C2 / (4 * np.pi**3 * C1**3 * c**2)) ** 0.25
C_c = (C2 / (c * (2 * np.pi * C1) ** 3)) ** 0.25
C_c_ich_stale = (0.4755 / (1.402 * (2 * np.pi * 0.6137) ** 3)) ** 0.25
print("\nStała C w R_j = C·(ρQ³/νγ)^(1/4), granica r ≫ l:")
print(f"  (a) We z prędkości średniej:            C = {C_a:.4f}   [Mallik i in. 2026, r. (4.7): 0,286]")
print(f"  (b) We ze strumienia pędu (C2):         C = {C_b:.4f}")
print(f"  (c) wzory (3.2)–(3.5) Bhagata i in. 2021: C = {C_c:.4f} "
      f"(z ich stałymi: {C_c_ich_stale:.4f})   [w pracy podano 0,2705]")

# ---------------------------------------------------------------------------
# Skok przy skończonym l: gdzie We(r) = 1?
# ---------------------------------------------------------------------------
R_ST = (rho * Q**3 / (nu * gamma)) ** 0.25
We_a = lambda r: rho * (C1 * U(r)) ** 2 * h(r) / gamma
We_b = lambda r: C2 * rho * U(r) ** 2 * h(r) / gamma
Rj_a = brentq(lambda r: We_a(r) - 1, r_bl, 0.2)
Rj_b = brentq(lambda r: We_b(r) - 1, r_bl, 0.2)
print(f"\nPrzy Q = 1 L/min, woda:  R_ST = (ρQ³/νγ)^(1/4) = {R_ST*1e3:.1f} mm")
print(f"  (a) granica r≫l: {C_a*R_ST*1e3:.1f} mm, ze skończonym l: {Rj_a*1e3:.1f} mm")
print(f"  (b) granica r≫l: {C_b*R_ST*1e3:.1f} mm, ze skończonym l: {Rj_b*1e3:.1f} mm")
print("  dla porównania: symulacja Mallika i in. 2026 (Q = 1 L/min, γ = 0,072): 25,3 mm")

# ---------------------------------------------------------------------------
# Wykresy
# ---------------------------------------------------------------------------
r = np.linspace(r_bl, 0.045, 400)
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 4.3))

ax1.plot(r * 1e3, h(r) * 1e3, lw=2, color="#1f77b4")
ax1.set_xlabel("r [mm]"); ax1.set_ylabel("h [mm]")
ax1.set_title("Grubość filmu (Watson), woda, Q = 1 L/min")
ax1.grid(alpha=0.3)

ax2.plot(r * 1e3, U(r), lw=2, color="#d62728")
ax2.set_xlabel("r [mm]"); ax2.set_ylabel("U_s [m/s]")
ax2.set_title("Prędkość powierzchni")
ax2.grid(alpha=0.3)

ax3.semilogy(r * 1e3, We_a(r), lw=2, label="(a) We z prędkości średniej")
ax3.semilogy(r * 1e3, We_b(r), lw=2, ls="--", label="(b) We ze strumienia pędu")
ax3.axhline(1, color="gray", ls=":")
for Rj, kol in [(Rj_a, "C0"), (Rj_b, "C1")]:
    ax3.axvline(Rj * 1e3, color=kol, lw=0.8)
ax3.axvline(25.3, color="k", lw=1.2, ls="-.", label="Mallik i in. 2026 (symulacja): 25,3 mm")
ax3.set_xlabel("r [mm]"); ax3.set_ylabel("We")
ax3.set_title("Liczba Webera: skok tam, gdzie We = 1")
ax3.legend(fontsize=7)
ax3.grid(alpha=0.3, which="both")

fig.tight_layout()
fig.savefig(TU / "wykresy" / "e1_03_film_watsona.png", dpi=150)
print(f"\nzapisano {TU / 'wykresy' / 'e1_03_film_watsona.png'}")
