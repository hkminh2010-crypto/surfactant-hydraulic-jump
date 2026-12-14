"""
Etap 3a, skrypt 3: czy wolno było pominąć naprężenie Marangoniego?

W 3a gradient γ(r) NIE działa na przepływ. Sprawdzamy, jak duży byłby:
  τ_M = |dγ/dr|            – naprężenie Marangoniego na powierzchni [Pa]
  τ_w = μ c U / h          – naprężenie lepkie przy dnie w filmie Watsona
                             (μ ∂u/∂z w z = 0, c = f'(0) = 1,402)
Stosunek S = τ_M / τ_w. Jeśli S ≪ 1 → 3a spójne; jeśli S ~ 1 → 3a jest tylko
przybliżeniem i wynik musi poczekać na 3b.
"""
import numpy as np
from watson import Ciecz, c
from surfaktant import FilmZSurfaktantem

woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0, GAMMA_EQ = 1.0e-3 / 60, 2.0e-3, 0.038
mu = woda.rho * woda.nu

print("θ_eq  θ_in  Da     R_j/R_eq   max S (r_bl..R_j)   przy r [mm]")
for th_eq in (0.5, 0.9):
    for th_in in (0.0, th_eq):
        M = FilmZSurfaktantem(Q, d0, woda, GAMMA_EQ, th_eq, theta_in=th_in)
        for Da in (0.1, 0.3, 1, 3, 30, 300):
            R, th = M.promien_skoku(Da, zwroc_theta=True)
            if not np.isfinite(R):
                print(f"{th_eq:<5} {th_in:<5} {Da:<6g} model poza zakresem"); continue
            r = np.linspace(M.F.r_bl, R, 4000)
            gam = M.gamma(th(r))
            dg = np.gradient(gam, r)
            S = np.abs(dg) / (mu * c * M.F.U(r) / M.F.h(r))
            i = np.argmax(S)
            print(f"{th_eq:<5} {th_in:<5} {Da:<6g} {R/M.R_eq['K1']:8.4f}   {S[i]:10.3f}          {r[i]*1e3:6.1f}")
