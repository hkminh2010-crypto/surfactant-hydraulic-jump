"""
Etap 3, skrypt 8: skąd rozbieżność γ przy CMC (model 30 mN/m vs ok. 36–38 mN/m)?

Dane: punkty SDS odczytane automatycznie (dopasowanie wzorca pierścienia) z rys. 5a
w Rubio i in. 2026 (arXiv 2605.03504v1, s. 10); autorzy podają, że to dane Tajimy i in. 1970.
Kalibracja osi: γ = 80 − (y − 62)/12,8 mN/m, log10 c = (x − 1210)/162,5 (piksele kadru,
sprawdzone na etykietach 70 mN/m i 10⁰). Odczyt pominął kilka nakładających się punktów.
Plik: parametry/sds_tajima_rys5a.csv. Punkt c = 11,3 mM jest powyżej CMC i nie jest dopasowywany.

Porównujemy równanie stanu Langmuira  γ = γ0 − n R T Γ∞ ln(1 + K c):
  (A) parametry podane w pracy: n = 1, Γ∞ = 3,9 µmol/m², K = L_d/Γ∞ = 9,49 m³/mol
  (B) n = 1, Γ∞ = 3,9 µmol/m² (stałe), dopasowane K
  (C) n = 2 (jon + przeciwjon, bez soli), Γ∞ = 3,9 µmol/m², dopasowane K
  (D) n = 1, dopasowane Γ∞ i K („efektywny Langmuir")
T = 298,15 K (żadna z prac nie podaje temperatury – założenie).
"""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt

KAT = Path(__file__).parent
d = np.loadtxt(KAT / "parametry" / "sds_tajima_rys5a.csv", delimiter=",", skiprows=1)
c, g = d[:, 0], d[:, 1] * 1e-3
m = c < 8.1
RT, G0, Ginf = 8.314 * 298.15, 0.072, 3.9e-6

def model(cc, n, Gi, K):
    return G0 - n * RT * Gi * np.log1p(K * cc)

wyn = {}
wyn["A: podane w pracy (n=1)"] = (1, Ginf, 3.7e-5 / Ginf)
for nazwa, n in (("B: n=1, dopasowane K", 1), ("C: n=2, dopasowane K", 2)):
    r = least_squares(lambda p: model(c[m], n, Ginf, 10**p[0]) - g[m], [0.0])
    wyn[nazwa] = (n, Ginf, 10**r.x[0])
r = least_squares(lambda p: model(c[m], 1, p[0] * 1e-6, 10**p[1]) - g[m], [4.0, 0.0])
wyn["D: n=1, dopasowane Γ∞ i K"] = (1, r.x[0] * 1e-6, 10**r.x[1])

cs = np.logspace(-4, 1.2, 300)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.semilogx(c, g * 1e3, "ko", mfc="none", label="SDS, rys. 5a (Tajima 1970)")
print(f"{'wariant':32s} {'n':>2} {'Γ∞ [µmol/m²]':>13} {'K [m³/mol]':>11} {'L_d=KΓ∞ [µm]':>13} "
      f"{'RMS [mN/m]':>10} {'γ(CMC) [mN/m]':>13}")
for (nazwa, (n, Gi, K)), kol in zip(wyn.items(), ["C3", "C0", "C2", "C1"]):
    rms = np.sqrt(np.mean((model(c[m], n, Gi, K) - g[m]) ** 2)) * 1e3
    print(f"{nazwa:32s} {n:2d} {Gi*1e6:13.2f} {K:11.3g} {K*Gi*1e6:13.3g} {rms:10.2f} "
          f"{model(8.1, n, Gi, K)*1e3:13.1f}")
    ax.semilogx(cs, model(cs, n, Gi, K) * 1e3, c=kol, label=f"{nazwa} (RMS {rms:.1f})")
ax.axvline(8.1, c="gray", ls=":")
ax.set(xlabel="c [mol/m³ = mM]", ylabel="γ [mN/m]", ylim=(20, 76),
       title="SDS: równanie stanu Langmuira vs dane z rys. 5a")
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(KAT / "wykresy" / "e3_08_rownanie_stanu_sds.png", dpi=130)
