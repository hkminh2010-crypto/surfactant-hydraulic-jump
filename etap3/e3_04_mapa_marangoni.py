"""
Etap 3b, skrypt 1: R_j(Da) z naprężeniem Marangoniego (model całkowy, marangoni.py).

Przypadek przykładowy jak w 3a: woda, γ0 = 72, γ_eq = 38 mN/m, Q = 1 L/min, d₀ = 2 mm,
θ_in = 0. Skanujemy θ_eq ∈ {0,5; 0,9; 0,99} i dwa warunki na końcu filmu (przy skoku):
  'swobodny'  – brak naprężenia Marangoniego w R (powierzchnia „wypuszcza" surfaktant),
  'rownowaga' – θ(R) = θ_eq (powierzchnia za skokiem jest w równowadze).
Dla porównania: ten sam film BEZ Marangoniego (jak 3a).

Kontynuacja: idziemy od dużego Da do małego, każde rozwiązanie startuje z poprzedniego.
Gdy solver zawiedzie, wstawiamy pośrednie Da (do 4 połowień kroku).
Wyniki: dane/e3_04_mapa.npz (rysunki robi e3_05).
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np

from watson import Ciecz
from marangoni import FilmMarangoni, L_REF

warnings.filterwarnings("ignore", category=RuntimeWarning)
woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
Q, d0, GAMMA_EQ = 1.0e-3 / 60, 2.0e-3, 0.038
DA = np.logspace(2, -2, 25)


def diagnostyka(M, R, s):
    r = np.linspace(M.r_bl, R, 3000)
    Y = s.sol(r / L_REF)
    us, ub, h = M.pola(r, Y[0] * M.q * M.U0, Y[1], Y[2] * L_REF * M.U0)
    tau_s = M.mu * (4 * us - 6 * ub) / h
    tau_w = M.mu * (6 * ub - 2 * us) / h
    return dict(gmin=M.g0 - M.nRTG * Y[1].max(), thmax=-np.expm1(-Y[1].max()),
                mobil=np.min(us / (1.5 * ub)), S=np.max(np.abs(tau_s) / tau_w))


def przebieg(th_eq, war):
    M = FilmMarangoni(Q, d0, woda, GAMMA_EQ, th_eq, warunek_konca=war)
    wyn = {k: np.full(len(DA), np.nan) for k in ("R", "gmin", "thmax", "mobil", "S")}
    s, R, D_ok = None, None, None
    for i, Da in enumerate(DA):
        D, proby = Da, 0
        while True:
            R2, s2 = M.promien_skoku(D, R_start=R, zgadniecie=s)
            if np.isfinite(R2):
                R, s, D_ok = R2, s2, D
                if D == Da:
                    break
                D = Da                       # krok pośredni się udał → wracamy do celu
            elif D_ok is not None and proby < 4 and M.status.startswith(("solve_bvp", "nie zn")):
                D = np.sqrt(D * D_ok)        # mniejszy krok w Da
                proby += 1
            else:
                break
        if not np.isfinite(R2) or D != Da:
            print(f"   θ_eq={th_eq} {war:9s} Da={Da:8.3g}: {M.status}", flush=True)
            if not M.status.startswith("γ"):
                s, R, D_ok = None, None, None     # start od nowa
            continue
        wyn["R"][i] = R / M.Req
        for k, v in diagnostyka(M, R, s).items():
            wyn[k][i] = v
    wyn["bezM"] = np.array([M.bez_marangoniego(D) / M.Req for D in DA])
    return M, wyn


if __name__ == "__main__":
    wyniki = {}
    t0 = time.time()
    for th_eq in (0.5, 0.9, 0.99):
        for war in ("swobodny", "rownowaga"):
            M, w = przebieg(th_eq, war)
            for k, v in w.items():
                wyniki[f"{th_eq}_{war}_{k}"] = v
            print(f"θ_eq={th_eq} {war:9s} gotowe ({time.time()-t0:.0f} s)", flush=True)
    wyniki["Da"] = DA
    wyniki["R0_Req"] = M.R0 / M.Req
    wyniki["Req_mm"] = M.Req * 1e3
    np.savez(Path(__file__).parent / "dane" / "e3_04_mapa.npz", **wyniki)

    # tabela
    pokaz = [100, 31.6, 10, 3.16, 1, 0.316, 0.1, 0.01]
    idx = [int(np.argmin(abs(DA - x))) for x in pokaz]
    print(f"\nR_eq (model całkowy) = {M.Req*1e3:.2f} mm, R_0/R_eq = {M.R0/M.Req:.4f}")
    print("R_j/R_eq;  Da: " + "  ".join(f"{DA[i]:7.3g}" for i in idx))
    for th_eq in (0.5, 0.9, 0.99):
        print(f"θ_eq={th_eq} bez Marangoniego: " + "  ".join(f"{wyniki[f'{th_eq}_swobodny_bezM'][i]:7.4f}" for i in idx))
        for war in ("swobodny", "rownowaga"):
            print(f"θ_eq={th_eq} {war:9s} R     : " + "  ".join(f"{wyniki[f'{th_eq}_{war}_R'][i]:7.4f}" for i in idx))
            print(f"{'':>9} {'':9s} γmin  : " + "  ".join(f"{wyniki[f'{th_eq}_{war}_gmin'][i]*1e3:7.1f}" for i in idx))
            print(f"{'':>9} {'':9s} u_s/u_s0: " + "  ".join(f"{wyniki[f'{th_eq}_{war}_mobil'][i]:7.3f}" for i in idx))
            print(f"{'':>9} {'':9s} S     : " + "  ".join(f"{wyniki[f'{th_eq}_{war}_S'][i]:7.3f}" for i in idx))
