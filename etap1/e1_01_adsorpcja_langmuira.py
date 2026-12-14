"""
Etap 1, przykład 1: pierwsze równanie różniczkowe w SciPy.

Rozwiązujemy kinetykę adsorpcji Langmuira (patrz plan.md, punkt 4.2):

    dΓ/dt = k_a · c · (1 − Γ/Γ_∞) − k_d · Γ

Γ    – stężenie powierzchniowe surfaktantu [mol/m²]
Γ_∞  – maksymalne stężenie powierzchniowe (pełna warstwa) [mol/m²]
c    – stężenie w objętości cieczy [mol/m³] (tu: stałe)
k_a  – stała adsorpcji [m/s],  k_d – stała desorpcji [1/s]

Po podzieleniu przez Γ_∞ i wprowadzeniu θ = Γ/Γ_∞ (stopień pokrycia, 0..1):

    dθ/dt = a·(1 − θ) − k_d·θ,      gdzie a = k_a·c/Γ_∞

To równanie liniowe ma rozwiązanie dokładne (przy θ(0) = 0):

    θ(t) = θ_eq · (1 − exp(−t/τ_ads)),
    θ_eq  = a / (a + k_d),     τ_ads = 1 / (a + k_d)

Pracujemy w zmiennych BEZWYMIAROWYCH (s = t/τ_ads), więc nie potrzebujemy
żadnych liczb z literatury: wszystko zależy tylko od θ_eq.
Prawdziwe wartości k_a, k_d, Γ_∞ dla SDS/SDBS/Tritonu zbierzemy później,
każdą ze źródłem.

Cel przykładu:
 1) nauczyć się solve_ivp,
 2) ZWERYFIKOWAĆ kod numeryczny rozwiązaniem dokładnym (tak samo będziemy
    weryfikować model skoku w etapie 2),
 3) zobaczyć, skąd w hipotezie bierze się liczba Damköhlera.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

KATALOG_WYKRESOW = Path(__file__).parent / "wykresy"
KATALOG_WYKRESOW.mkdir(exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Równanie i jego rozwiązanie dokładne (w czasie bezwymiarowym s = t/τ_ads)
# ---------------------------------------------------------------------------
def prawa_strona(s, theta, theta_eq):
    """dθ/ds. Po przeskalowaniu czasu przez τ_ads równanie ma postać
    dθ/ds = θ_eq − θ  (sprawdź to na kartce! to dobre ćwiczenie)."""
    return theta_eq - theta


def theta_dokladne(s, theta_eq):
    """Rozwiązanie analityczne przy θ(0) = 0."""
    return theta_eq * (1.0 - np.exp(-s))


def napiecie_bezwymiarowe(theta):
    """Równanie stanu Szyszkowskiego/Langmuira:
        γ = γ_0 + R·T·Γ_∞ · ln(1 − θ)
    Zapisujemy obniżenie napięcia w jednostkach R·T·Γ_∞:
        Π = (γ_0 − γ) / (R·T·Γ_∞) = −ln(1 − θ)
    (Π to tzw. ciśnienie powierzchniowe; im większe, tym niższe γ.)"""
    return -np.log(1.0 - theta)


# ---------------------------------------------------------------------------
# 2. Rozwiązanie numeryczne i porównanie z dokładnym
# ---------------------------------------------------------------------------
s_koniec = 6.0
s_siatka = np.linspace(0.0, s_koniec, 300)
wartosci_theta_eq = [0.3, 0.6, 0.9]
kolory = ["#1f77b4", "#ff7f0e", "#2ca02c"]

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 4.4))

for theta_eq, kolor in zip(wartosci_theta_eq, kolory):
    rozw = solve_ivp(
        prawa_strona, (0.0, s_koniec), y0=[0.0], args=(theta_eq,),
        t_eval=s_siatka, rtol=1e-8, atol=1e-11,
    )
    th_num = rozw.y[0]
    th_dok = theta_dokladne(s_siatka, theta_eq)
    blad = np.max(np.abs(th_num - th_dok))
    print(f"θ_eq = {theta_eq:.1f}:  maks. błąd |numeryczne − dokładne| = {blad:.2e}")

    ax1.plot(s_siatka, th_dok, color=kolor, lw=2, label=f"dokładne, θ_eq={theta_eq}")
    ax1.plot(s_siatka[::20], th_num[::20], "o", color=kolor, ms=5, mfc="none")
    ax2.plot(s_siatka, napiecie_bezwymiarowe(th_dok), color=kolor, lw=2,
             label=f"θ_eq={theta_eq}")

ax1.set_xlabel("czas bezwymiarowy  s = t / τ_ads")
ax1.set_ylabel("stopień pokrycia  θ = Γ / Γ_∞")
ax1.set_title("Adsorpcja Langmuira\n(linie: wzór dokładny, kółka: solve_ivp)")
ax1.legend(fontsize=8)
ax1.grid(alpha=0.3)

ax2.set_xlabel("czas bezwymiarowy  s = t / τ_ads")
ax2.set_ylabel("Π = (γ_0 − γ) / (R T Γ_∞)")
ax2.set_title("Spadek napięcia powierzchniowego\n(równanie Szyszkowskiego)")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.3)

# ---------------------------------------------------------------------------
# 3. Jak dokładność zależy od tolerancji rtol? (test zbieżności w miniaturze)
# ---------------------------------------------------------------------------
tolerancje = np.logspace(-2, -11, 10)
bledy = []
for rtol in tolerancje:
    r = solve_ivp(prawa_strona, (0.0, s_koniec), [0.0], args=(0.6,),
                  t_eval=s_siatka, rtol=rtol, atol=rtol * 1e-3)
    bledy.append(np.max(np.abs(r.y[0] - theta_dokladne(s_siatka, 0.6))))

ax3.loglog(tolerancje, bledy, "o-", color="#444")
ax3.loglog(tolerancje, tolerancje, "--", color="gray", label="błąd = rtol")
ax3.invert_xaxis()
ax3.set_xlabel("tolerancja względna rtol")
ax3.set_ylabel("maks. błąd względem wzoru dokładnego")
ax3.set_title("Weryfikacja: mniejsza tolerancja → mniejszy błąd")
ax3.legend(fontsize=8)
ax3.grid(alpha=0.3, which="both")

fig.tight_layout()
plik1 = KATALOG_WYKRESOW / "e1_01_adsorpcja.png"
fig.savefig(plik1, dpi=150)
print(f"zapisano {plik1}")

# ---------------------------------------------------------------------------
# 4. Zapowiedź hipotezy: skąd liczba Damköhlera?
# ---------------------------------------------------------------------------
# Bardzo uproszczony obraz (BEZ przepływu, BEZ rozciągania powierzchni,
# BEZ Marangoniego): kawałek powierzchni "żyje" przez czas τ_film, zanim
# dopłynie do skoku. Do tego czasu zdąży się pokryć w stopniu
#     θ_skok = θ_eq · (1 − exp(−τ_film/τ_ads)) = θ_eq · (1 − exp(−Da)).
# To NIE jest wynik projektu, tylko intuicja: prawdziwy model z etapu 3
# ma pokazać, czy i jak ten obraz się zmienia.
Da = np.logspace(-2, 2, 200)
fig2, ax = plt.subplots(figsize=(6, 4.2))
for theta_eq, kolor in zip(wartosci_theta_eq, kolory):
    th_skok = theta_dokladne(Da, theta_eq)
    ax.semilogx(Da, napiecie_bezwymiarowe(th_skok) / napiecie_bezwymiarowe(theta_eq),
                color=kolor, lw=2, label=f"θ_eq={theta_eq}")
ax.axvline(1.0, color="gray", ls=":")
ax.text(0.012, 0.85, "Da ≪ 1:\nwolny surfaktant,\nγ ≈ γ_0 (czysta woda)", fontsize=8)
ax.text(8, 0.25, "Da ≫ 1:\nszybki surfaktant,\nγ ≈ γ_eq", fontsize=8)
ax.set_xlabel("Da = τ_film / τ_ads")
ax.set_ylabel("ułamek równowagowego spadku napięcia")
ax.set_title("Intuicja (model zabawkowy, bez przepływu)")
ax.legend(fontsize=8, loc="center right")
ax.grid(alpha=0.3, which="both")
fig2.tight_layout()
plik2 = KATALOG_WYKRESOW / "e1_01_damkohler_intuicja.png"
fig2.savefig(plik2, dpi=150)
print(f"zapisano {plik2}")
