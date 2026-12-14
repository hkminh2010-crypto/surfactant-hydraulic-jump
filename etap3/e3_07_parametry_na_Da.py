"""
Etap 3, skrypt 7: z parametrów literaturowych → θ_eq, τ_ads, γ_eq, Da dla układu Bhagata.

Czyta parametry/parametry_surfaktantow.csv. Domyślnie używa TYLKO wierszy ze statusem
ZWERYFIKOWANE (czyli takich, które ktoś przeczytał w PDF-ie: strona/tabela wpisana).
Opcja --niezweryfikowane pozwala przetestować skrypt na kandydatach z wyszukiwarki;
wynik jest wtedy oznaczony na każdej linii i NIE nadaje się do raportu.

Użycie:
    python e3_07_parametry_na_Da.py SDS 0.5 1 2 4 8          # stężenia w mM (= mol/m³)
    python e3_07_parametry_na_Da.py SDS 1 8 --niezweryfikowane

Wzory (te same co w 3a, kinetyka Langmuira):
    dθ/dt = k_a c (1 − θ) − k_d θ   ⇒   θ_eq = k_a c/(k_a c + k_d),  τ_ads = 1/(k_a c + k_d)
    γ_eq = γ0 + n R T Γ∞ ln(1 − θ_eq)       (n = 1 niejonowy; dla jonowego bez soli często
                                             n = 2 – to trzeba sprawdzić w źródle!)
    δ = Γ∞ θ_eq / c   – „głębokość zubożenia": warstwa roztworu, z której trzeba zabrać
                        surfaktant, by pokryć powierzchnię; czas dyfuzji ~ δ²/D
"""
import csv
import sys
from pathlib import Path

import numpy as np

from watson import Ciecz
from surfaktant import FilmZSurfaktantem

R_GAZ, T = 8.314, 298.15          # J/(mol K), K  (temperatura do sprawdzenia w źródle!)
KAT = Path(__file__).parent


def wczytaj(surf, tez_niezweryfikowane):
    par, status = {}, {}
    with open(KAT / "parametry" / "parametry_surfaktantow.csv", encoding="utf-8") as f:
        for w in csv.DictReader(f):
            if w["surfaktant"] != surf or not w["wartosc"].strip():
                continue
            if w["status"] in ("ZWERYFIKOWANE", "WLASNE_DOPASOWANIE") or (tez_niezweryfikowane and w["status"] == "NIEZWERYFIKOWANE"):
                par[w["parametr"]] = float(w["wartosc"])
                status[w["parametr"]] = w["status"]
    return par, status


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    tez = "--niezweryfikowane" in sys.argv
    surf, stez = arg[0], [float(x) for x in arg[1:]] or [1.0]
    par, status = wczytaj(surf, tez)
    znak = "  [NIEZWERYFIKOWANE – nie do raportu]" if "NIEZWERYFIKOWANE" in status.values() else ""
    print(f"{surf}: użyte parametry: " + ", ".join(f"{k}={v:g} ({status[k]})" for k, v in par.items()))
    # stała równowagi K [m³/mol]: z k_a/k_d albo z L_d/Γ∞ (L_d = k_a/k_d, Rubio i in. 2026, s. 4)
    if "K" in par:                       # własne dopasowanie równania stanu ma pierwszeństwo
        K = par["K"]
    elif {"k_a", "k_d"} <= par.keys():
        K = par["k_a"] / par["k_d"]
    elif {"L_d", "Gamma_inf"} <= par.keys():
        K = par["L_d"] / par["Gamma_inf"]
    else:
        print("Brak k_a/k_d i brak L_d → nie da się policzyć θ_eq. Uzupełnij tabelę.")
        return
    n = par.get("n_jony", 1.0)
    G = par.get("Gamma_inf", np.nan)
    woda = Ciecz("woda", 1000.0, 1.002e-6, 0.072)
    ma_ka = "k_a" in par
    print(f"K = {K:.4g} m³/mol;  T = {T} K (źródła nie podają temperatury – założenie);  n = {n:g}")
    if "CMC" in par:
        print(f"CMC = {par['CMC']:g} mM – powyżej CMC model monomerowy nie obowiązuje wprost")
    kol = "Da" if ma_ka else "X = Da/k_a [mol·s/m³]"
    print(f"\n{'c [mM]':>7} {'c/CMC':>6} {'θ_eq':>8} {'γ_eq [mN/m]':>11} {'δ [µm]':>8} "
          f"{'t_dyf [ms]':>10}   {kol} (Q = 0,5 … 1,3 L/min){znak}")
    for c in stez:
        th = K * c / (1 + K * c)
        g_eq = 0.072 - n * R_GAZ * T * G * np.log(1 + K * c)       # = γ0 + nRTΓ∞ ln(1−θ)
        delta = G * th / c                                           # m
        t_dyf = delta**2 / par["D"] * 1e3 if "D" in par else np.nan
        g_mod = g_eq if g_eq > 0.02 else 0.038
        wart = []
        for Ql in (0.5, 1.3):
            M = FilmZSurfaktantem(Ql * 1e-3 / 60, 2e-3, woda, g_mod, min(th, 0.999))
            X = M.tau_film() * (c + 1 / K)          # τ_ads = 1/(k_a c + k_d) = 1/(k_a (c + 1/K))
            wart.append(X * par["k_a"] if ma_ka else X)
        cmc = f"{c/par['CMC']:6.2f}" if "CMC" in par else "   ?  "
        print(f"{c:7.3g} {cmc} {th:8.4f} {g_eq*1e3:11.1f} {delta*1e6:8.2f} {t_dyf:10.3g}   "
              f"{wart[0]:.3g} … {wart[1]:.3g}{znak}")
    if not ma_ka:
        print("\nk_a nieznane. Da = k_a·X; dla Da = 1 potrzeba k_a = 1/X (odwrotność kolumny X).")
    print("t_dyf = δ²/D: jeśli t_dyf ≳ τ_film (14 ms przy 1 L/min) albo ≳ τ_ads, dopływ ogranicza dyfuzja.")
    print("Porównaj γ_eq z ZMIERZONYM γ(c) ze źródła – duża różnica = parametry do siebie nie pasują.")


if __name__ == "__main__":
    main()
