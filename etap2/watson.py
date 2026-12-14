"""
Moduł: film Watsona (1964) i kryteria skoku. Używany w etapie 2 i dalej.

Wyprowadzenie i weryfikacja stałych: etap1/02_profil_watsona.md, e1_02, e1_03.
    U(r) = Q² / (2π² C1² c² ν (r³ + l³))     (prędkość powierzchni)
    h(r) = π C1 c² ν (r³ + l³) / (Q r)        (grubość filmu)
Stała l: warunek Bhagata i in. (2018, arXiv v1, s. 4): w r_bl = 0,1833 d₀ Re^(1/3),
Re = 4Q/(πνd₀), prędkość powierzchni = średnia prędkość strumienia 4Q/(πd₀²).
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

_st = np.load(Path(__file__).parent / "dane" / "stale_watsona.npz")
c, C1, C2 = float(_st["c"]), float(_st["C1"]), float(_st["C2"])
g = 9.81


@dataclass
class Ciecz:
    nazwa: str
    rho: float     # kg/m³
    nu: float      # m²/s
    gamma: float   # N/m


class FilmWatsona:
    def __init__(self, Q, d0, ciecz: Ciecz):
        self.Q, self.d0, self.p = Q, d0, ciecz
        nu = ciecz.nu
        Re = 4 * Q / (np.pi * nu * d0)
        self.r_bl = 0.1833 * d0 * Re ** (1 / 3)
        U_jet = Q / (np.pi * d0**2 / 4)
        self.A = Q**2 / (2 * np.pi**2 * C1**2 * c**2 * nu)
        self.l3 = self.A / U_jet - self.r_bl**3

    def U(self, r):
        return self.A / (r**3 + self.l3)

    def h(self, r):
        return np.pi * C1 * c**2 * self.p.nu * (r**3 + self.l3) / (self.Q * r)

    # --- liczby bezwymiarowe w różnych konwencjach ---
    def We_srednia(self, r):          # ū = C1·U  (Mallik i in. 2026)
        return self.p.rho * (C1 * self.U(r)) ** 2 * self.h(r) / self.p.gamma

    def We_C2(self, r):               # Bhagat, Wilson, Linden 2021, r. (3.4)
        return C2 * self.p.rho * self.U(r) ** 2 * self.h(r) / self.p.gamma

    def Fr2_C2(self, r):              # jw.: Fr² = 2 C2 U² / (g h)
        return 2 * C2 * self.U(r) ** 2 / (g * self.h(r))

    def promien_skoku(self, kryterium):
        """Najmniejsze r > r_bl, w którym kryterium(r) = 1."""
        f = lambda r: kryterium(self, r) - 1.0
        r_max = 0.3
        if f(self.r_bl) < 0:
            return np.nan
        return brentq(f, self.r_bl, r_max, xtol=1e-7)


KRYTERIA = {
    "K1: We(ū) = 1": lambda F, r: F.We_srednia(r),
    "K2: We(C2) = 1": lambda F, r: F.We_C2(r),
    "K3: 1/We(C2) + 1/Fr² = 1": lambda F, r: 1.0 / (1.0 / F.We_C2(r) + 1.0 / F.Fr2_C2(r)),
}


# ---------------------------------------------------------------------------
# Równanie (9) Bhagata i in. (2018, arXiv:1712.04255v1, s. 3)
# ---------------------------------------------------------------------------
# Odczytane z obrazu równania (8)–(9). Uproszczenia (nasze):
#   - pomijamy dp/dr (ciśnienie od krzywizny filmu), bo wymaga h'' i h''';
#   - pomijamy (η h')² w całkach (film cienki, mały spadek powierzchni).
# Wtedy, z f'' = −K f² (profil Watsona):  ∫ f f'' dη = −K·C3,  K = (3/2)c².
#   du/dr = [ρ g h² u C1 + γ u C1 + (μ r u²/h)(−K C3)] / [D · ρ u² h r C3]
#   D = 1 − 1/We_E − 1/Fr_E²,  We_E = ρ u² h C3/(γ C1),  Fr_E² = u² C3/(g h C1)
#   h = Q / (2π r C1 u)   (masa)
# Test: dla γ → 0, g → 0 musi wyjść h² du/dr = −K ν, czyli dokładnie Watson.
from scipy.integrate import solve_ivp

C3 = float(_st["C3"])
K_W = 1.5 * c**2


def bhagat9_rhs(r, y, Q, ciecz: Ciecz, z_gamma=True, z_g=True):
    u = y[0]
    rho, nu, gam = ciecz.rho, ciecz.nu, (ciecz.gamma if z_gamma else 0.0)
    gg = g if z_g else 0.0
    h = Q / (2 * np.pi * r * C1 * u)
    D = 1.0
    if gam > 0:
        D -= gam * C1 / (rho * u**2 * h * C3)
    if gg > 0:
        D -= gg * h * C1 / (u**2 * C3)
    licznik = rho * gg * h**2 * u * C1 + gam * u * C1 - rho * nu * r * u**2 / h * K_W * C3
    return [licznik / (D * rho * u**2 * h * r * C3)]


def promien_skoku_bhagat9(Q, d0, ciecz: Ciecz, z_gamma=True, z_g=True, D_stop=1e-3):
    F = FilmWatsona(Q, d0, ciecz)                      # r_bl i U_jet jak wcześniej
    U_jet = Q / (np.pi * d0**2 / 4)

    def D_event(r, y, *a):
        u = y[0]
        h = Q / (2 * np.pi * r * C1 * u)
        D = 1.0 - (ciecz.gamma * C1 / (ciecz.rho * u**2 * h * C3) if z_gamma else 0) \
                - (g * h * C1 / (u**2 * C3) if z_g else 0)
        return D - D_stop
    D_event.terminal = True
    D_event.direction = -1
    sol = solve_ivp(bhagat9_rhs, (F.r_bl, 0.5), [U_jet], args=(Q, ciecz, z_gamma, z_g),
                    events=D_event, rtol=1e-9, atol=1e-12, dense_output=True)
    Rj = sol.t_events[0][0] if len(sol.t_events[0]) else np.nan
    return Rj, sol
