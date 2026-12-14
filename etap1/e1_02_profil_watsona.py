"""
Etap 1, przykład 2: profil prędkości Watsona (1964) jako problem brzegowy.

Wyprowadzenie (pełne w 02_profil_watsona.md):
  u(r, z) = U(r) · f(η),   η = z / h(r),   U = prędkość na powierzchni, f(1) = 1.
Z równania warstwy przyściennej i ciągłości dostajemy równanie na kształt profilu:

    f''(η) = −K · f(η)²,    f(0) = 0 (brak poślizgu na płycie),
                            f'(1) = 0 (brak naprężenia na swobodnej powierzchni),
                            f(1) = 1 (normalizacja: U to prędkość powierzchni).

Pomnożenie przez f' i scałkowanie daje f'² = (2K/3)(1 − f³), czyli
    c ≡ f'(0) = ∫₀¹ dF / √(1 − F³)    oraz   K = (3/2) c².

Ten program:
 1) znajduje c i K NUMERYCZNIE jako problem brzegowy (solve_bvp),
 2) porównuje z wartością DOKŁADNĄ (funkcja Beta),
 3) liczy całki C1 = ∫f dη, C2 = ∫f² dη, C3 = ∫f³ dη,
 4) porównuje z liczbami opublikowanymi:
      Bhagat, Wilson, Linden (2021), arXiv:2010.04107v3, s. 9:
          C1 = 0,6137, C2 = 0,4755, f'(0) = 1,402
      Mallik i in. (2026), arXiv:2609.22403v1, r. (4.3):
          I1 = 0,615, c = f'(0) = 1,402
 5) rysuje profil Watsona obok profilu parabolicznego f = 2η − η².
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_bvp, quad
from scipy.special import beta

KATALOG = Path(__file__).parent / "wykresy"
KATALOG.mkdir(exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Problem brzegowy z nieznanym parametrem: solve_bvp
# ---------------------------------------------------------------------------
# Mamy równanie 2. rzędu i jeden nieznany parametr K, czyli potrzebne są
# 3 warunki brzegowe: f(0) = 0, f'(1) = 0, f(1) = 1. solve_bvp znajduje
# naraz funkcję f(η) i liczbę K.
# (Uwaga z pierwszej próby: zwykła metoda strzałów "celująca" w f(1) = 1 nie
#  działa, bo f(1) ≤ 1 dla każdego strzału: f(1) − 1 dotyka zera, ale nie
#  zmienia znaku, więc brentq nie ma czego szukać.)
def rhs(eta, y, p):
    K = p[0]
    return np.vstack([y[1], -K * y[0] ** 2])          # y = [f, f']


def warunki(ya, yb, p):
    return np.array([ya[0], yb[1], yb[0] - 1.0])       # f(0)=0, f'(1)=0, f(1)=1


siatka = np.linspace(0, 1, 50)
zgadniecie = np.vstack([np.sin(np.pi * siatka / 2), np.pi / 2 * np.cos(np.pi * siatka / 2)])
rozw = solve_bvp(rhs, warunki, siatka, zgadniecie, p=[3.0], tol=1e-10, max_nodes=100000)
assert rozw.success, rozw.message

K_num = rozw.p[0]
c_num = rozw.sol(0.0)[1]
c_dok = beta(1 / 3, 1 / 2) / 3                         # ∫₀¹ (1−F³)^(−1/2) dF
print(f"f'(0): numerycznie {c_num:.10f}, dokładnie {c_dok:.10f}, "
      f"różnica {abs(c_num - c_dok):.1e}")
print(f"K:     numerycznie {K_num:.10f}, wzór (3/2)c² = {1.5 * c_dok**2:.10f}")

f = lambda eta: rozw.sol(eta)[0]

# ---------------------------------------------------------------------------
# 2. Całki kształtu
# ---------------------------------------------------------------------------
C1 = quad(lambda e: f(e), 0, 1)[0]
C2 = quad(lambda e: f(e) ** 2, 0, 1)[0]
C3 = quad(lambda e: f(e) ** 3, 0, 1)[0]
C1_dok = beta(2 / 3, 1 / 2) / 3 / c_dok   # ∫f dη = (1/c)∫F/√(1−F³) dF
C2_dok = (2 / 3) / c_dok          # z f'² = c²(1 − f³): ∫f² dη = (1/c)∫F²/√(1−F³) dF = 2/(3c)

print("\nPorównanie z literaturą:")
print(f"  f'(0) = {c_num:.4f}   | Bhagat i in. 2021: 1,402 | Mallik i in. 2026: 1,402")
print(f"  C1    = {C1:.4f}   | Bhagat i in. 2021: 0,6137 | Mallik i in. 2026 (I1): 0,615 | dokładnie {C1_dok:.4f}")
print(f"  C2    = {C2:.4f}   | Bhagat i in. 2021: 0,4755 | dokładnie 2/(3c) = {C2_dok:.4f}")
print(f"  C3    = {C3:.4f}   | (do użycia później)")

np.savez(Path(__file__).parent / "stale_watsona.npz", c=c_num, C1=C1, C2=C2, C3=C3)

# ---------------------------------------------------------------------------
# 3. Wykres profilu
# ---------------------------------------------------------------------------
eta = np.linspace(0, 1, 200)
fig, ax = plt.subplots(figsize=(5.2, 4.6))
ax.plot(f(eta), eta, lw=2.2, color="#1f77b4", label=f"Watson (f'(0) = {c_num:.3f})")
ax.plot(2 * eta - eta**2, eta, lw=1.8, ls="--", color="#ff7f0e",
        label="paraboliczny 2η − η² (f'(0) = 2)")
ax.set_xlabel("u / U_s   (prędkość / prędkość powierzchni)")
ax.set_ylabel("η = z / h   (wysokość / grubość filmu)")
ax.set_title("Kształt profilu prędkości w filmie")
ax.text(0.03, 0.92, "powierzchnia: ∂u/∂z = 0", fontsize=8)
ax.text(0.45, 0.03, "płyta: u = 0", fontsize=8)
ax.legend(fontsize=8, loc="center right")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(KATALOG / "e1_02_profil_watsona.png", dpi=150)
print(f"\nzapisano {KATALOG / 'e1_02_profil_watsona.png'}")
