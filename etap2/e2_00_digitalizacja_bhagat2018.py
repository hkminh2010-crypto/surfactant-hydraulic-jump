"""
Etap 2, krok 0: odczyt punktów pomiarowych R_j(Q) z rys. 3(a) w pracy
Bhagat, Jha, Linden, Wilson (2018), arXiv:1712.04255v1, s. 5.

Praca nie podaje danych w tabeli, więc odczytujemy je z wykresu (jak
WebPlotDigitizer, tylko automatycznie, po kolorach znaczników):
  - woda (pełne czerwone kółka), SDBS (szaroniebieskie romby),
    WP95/5 (czarne trójkąty).
Kalibracja osi z położeń znaczników podziałki (wykryte automatycznie).
Niepewność odczytu: ok. ±0,1 mm i ±0,002 L/min (1 piksel ≈ 0,035 mm),
dużo mniej niż słupki błędów na wykresie (ok. ±1–2 mm).
Wejście: PNG strony 5 wyrenderowany w 600 dpi i przycięty do panelu (a).
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

plik = Path(sys.argv[1])
im = np.asarray(Image.open(plik).convert("RGB")).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]

# kalibracja: środki znaczników podziałki (wykryte w osobnym kroku)
y_pix = np.array([88.5, 232.5, 376.0, 523.5, 667.5, 815.5, 959.0, 1102.5])
y_val = np.array([45, 40, 35, 30, 25, 20, 15, 10.0])
x_pix = np.array([368.5, 575.5, 782.5, 989.0, 1195.5, 1407.0])
x_val = np.array([0.3, 0.5, 0.7, 0.9, 1.1, 1.3])
ay, by_ = np.polyfit(y_pix, y_val, 1)
ax, bx = np.polyfit(x_pix, x_val, 1)
print(f"# kalibracja: max odchyłka y {np.abs(np.polyval([ay, by_], y_pix) - y_val).max():.3f} mm,"
      f" x {np.abs(np.polyval([ax, bx], x_pix) - x_val).max():.4f} L/min")

# obszar wykresu bez legendy
obszar = np.zeros_like(R, dtype=bool)
obszar[60:1095, 375:1500] = True
obszar[60:400, 375:1150] = False

maski = {
    "woda": (R > 200) & (G < 80) & (B < 80),
    "SDBS": (abs(R - 68) < 25) & (abs(G - 84) < 25) & (abs(B - 106) < 25),
    "WP95_5": (R < 60) & (G < 60) & (B < 60),
}
promien = {"woda": 11, "SDBS": 12, "WP95_5": 12}

wyniki = []
for nazwa, m in maski.items():
    m = m & obszar
    yy, xx = np.ogrid[-promien[nazwa]:promien[nazwa] + 1, -promien[nazwa]:promien[nazwa] + 1]
    dysk = xx**2 + yy**2 <= promien[nazwa] ** 2
    m = ndimage.binary_opening(m, structure=dysk)      # usuwa linie, słupki błędów, pierścienie
    lab, n = ndimage.label(m)
    for k in range(1, n + 1):
        ys, xs = np.nonzero(lab == k)
        if len(ys) < 300:
            continue
        xc, yc = xs.mean(), ys.mean()
        if nazwa == "WP95_5":                           # środek trójkąta: środek ciężkości jest 1/3 wys. nad podstawą
            yc = ys.mean()
        wyniki.append((nazwa, np.polyval([ax, bx], xc), np.polyval([ay, by_], yc), len(ys)))

print("ciecz,Q_L_min,R_mm,pole_px")
for w in sorted(wyniki):
    print(f"{w[0]},{w[1]:.3f},{w[2]:.2f},{w[3]}")
