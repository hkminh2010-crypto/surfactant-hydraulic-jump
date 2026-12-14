"""
Etap 2, krok 3: odczyt pomiarów R_j(Q) z rys. 13(b) w pracy
Mallik, Jasak, Wilson, Linden, Bhagat (2026), arXiv:2609.22403v1, s. 24.

Pełne kółka = eksperyment (szukamy ich), puste kwadraty = symulacja (usuwane
przez morfologiczne „otwarcie”, bo to cienkie ramki).
  - W2P 95/5 (zielone) i WG 8/7 (pomarańczowe): WŁASNE pomiary Mallika i in.,
    dysza 3 mm (s. 6), własności cieczy: tabela 1 (s. 6).
  - water+SDBS (fioletowe): to dane Bhagata i in. (2018), przeniesione na ten
    wykres. Używamy ich tylko do KONTROLI naszego odczytu z e2_00.
Wejście: PNG strony 24 w 600 dpi, przycięty do panelu (b).
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

im = np.asarray(Image.open(Path(sys.argv[1])).convert("RGB")).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]

y_pix = np.array([72.5, 279.0, 485.0, 691.0, 897.5, 1104.0]); y_val = np.array([50, 40, 30, 20, 10, 0.0])
x_pix = np.array([421.0, 797.0, 1173.0, 1549.0]);             x_val = np.array([0.5, 1.0, 1.5, 2.0])
ay, by_ = np.polyfit(y_pix, y_val, 1)
ax, bx = np.polyfit(x_pix, x_val, 1)
print(f"# kalibracja: max odchyłka y {np.abs(np.polyval([ay, by_], y_pix) - y_val).max():.3f} mm,"
      f" x {np.abs(np.polyval([ax, bx], x_pix) - x_val).max():.4f} L/min")

obszar = np.zeros_like(R, dtype=bool)
obszar[80:1095, 280:1615] = True
obszar[80:310, 280:1130] = False                     # legenda

kolory = {"W2P95_5": (27, 120, 55), "WG8_7": (222, 80, 5), "SDBS_kontrola": (94, 60, 153)}
rr = 10
yy, xx = np.ogrid[-rr:rr + 1, -rr:rr + 1]
dysk = xx**2 + yy**2 <= rr**2
print("ciecz,Q_L_min,R_mm,pole_px")
for nazwa, (r0, g0, b0) in kolory.items():
    m = (abs(R - r0) < 35) & (abs(G - g0) < 35) & (abs(B - b0) < 35) & obszar
    m = ndimage.binary_opening(m, structure=dysk)
    lab, n = ndimage.label(m)
    for k in range(1, n + 1):
        ys, xs = np.nonzero(lab == k)
        if len(ys) < 250:
            continue
        print(f"{nazwa},{np.polyval([ax, bx], xs.mean()):.3f},{np.polyval([ay, by_], ys.mean()):.2f},{len(ys)}")
