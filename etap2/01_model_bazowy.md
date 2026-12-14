# Etap 2: model bazowy v1 i kamień milowy M2

## 1. Co porównujemy

**Dane:** rys. 3(a) w Bhagat, Jha, Linden, Wilson (2018), arXiv:1712.04255v1, s. 5. Praca nie podaje tabeli, więc punkty odczytano z wykresu (`e2_00_digitalizacja_bhagat2018.py`, wynik w `dane/bhagat2018_fig3a.csv`). Mamy 17 punktów: woda 6, WP95/5 6, SDBS 5. Kalibracja osi trafia w znaczniki podziałki z dokładnością do 0,07 mm. Niepewność odczytu jest ok. 10 razy mniejsza niż słupki błędów pomiaru (±1–2 mm). Kontrola: podpis rys. 1 tej pracy podaje dla wody 26 mm przy Q = 1 L/min, a z wykresu odczytujemy 26,55 mm przy 1,02 L/min.

Wody „vertical target” (puste kółka) nie użyto, bo to inna geometria.

**Model v1 (bez parametrów dopasowywanych):**
- film Watsona: U(r), h(r) z etapu 1 (moduł `watson.py`);
- stała l z warunku Bhagata i in. (2018): w r_bl = 0,1833 d₀ Re^(1/3) prędkość powierzchni równa się prędkości strumienia;
- własności cieczy z tabeli 1 pracy, dysza d₀ = 2 mm;
- kryterium skoku w trzech wersjach:
  - K1: We(ū) = 1 (ū to prędkość średnia; konwencja Mallika i in. 2026),
  - K2: We(C₂) = 1 (konwencja Bhagata, Wilsona i Lindena 2021),
  - K3: 1/We + 1/Fr² = 1 (jw., z grawitacją; r. 3.4 tamtej pracy).

**Kryterium M2** ustalono i wpisano do plan.md **przed** porównaniem: średni |błąd względny| < 10% dla każdej cieczy.

## 2. Wynik

| Kryterium | woda | WP95/5 | SDBS | M2 |
|---|---|---|---|---|
| K1: We(ū) = 1 | 3,5% (maks. 6,7%) | 2,8% (5,1%) | 8,5% (11,1%) | ✅ (SDBS blisko progu) |
| K2: We(C₂) = 1 | 4,2% (8,4%) | 3,7% (6,3%) | 2,9% (5,5%) | ✅ |
| K3: + grawitacja | 4,2% (8,3%) | 3,5% (6,1%) | 3,0% (5,7%) | ✅ |

**Kamień milowy M2 jest formalnie spełniony.**

## 3. Dlaczego nie ogłaszam pełnego sukcesu (krytycznie)

1. **M2 nie rozstrzyga sporu Bhagat–Bohr.** Kryterium „We = 1” to założenie wzięte od Bhagata. Zgodność z danymi tej samej grupy nie dowodzi, że mechanizm jest prawdziwy. Duchesne i in. (2019) kwestionują właśnie to założenie. Klasycznego kryterium grawitacyjnego Watsona nie da się na tych danych sprawdzić, bo wymaga ono głębokości za skokiem H, której Bhagat i in. nie podają.
2. **Dane nie rozróżniają kryteriów.** K1, K2 i K3 mieszczą się w 10%. Grawitacja (K3 a K2) nic nie zmienia, zgodnie z oczekiwaniem, bo Q ≈ 1 L/min jest ok. 180 razy mniejsze od krytycznego Q*_C dla wody (Bhagat, Wilson, Linden 2021, tabela 1).
3. **Wynik jest odporny na niepewne założenia** (`e2_02`, test 1). Zmiana prędkości strumienia o ±20–25% albo współczynnika r_bl o ±20% przesuwa R_j o najwyżej 1,2%.

## 4. Ciekawa obserwacja: SDBS skacze dalej, niż przewiduje γ^(−1/4)

Test 2 (`e2_02`): do każdej cieczy dopasowano R = k·Q^(3/4). Stosunek k_SDBS / k_woda porównano z przewidywaniem (γ_woda/γ_SDBS)^(1/4) przy γ_SDBS = 38 mN/m. W tym porównaniu stała C się skraca, więc test nie zależy od wyboru kryterium.

- **pomiar: 1,280 ± 0,031**
- **przewidywanie: 1,174**

Różnica jest ok. 3,4σ, licząc tylko rozrzut punktów. Żeby skalowanie γ^(−1/4) się zgadzało, SDBS musiałby mieć γ ≈ 27 mN/m (przedział 1σ: 24–30), a nie 38.

**Możliwe wyjaśnienia (nie wybieram żadnego bez dalszych danych):**
- a) γ = 38 mN/m wzięto z literatury (Sun i in. 2014), a nie zmierzono dla tego roztworu. Prawdziwe γ mogło być inne. Do sprawdzenia w Sun i in. (2014).
- b) Efekty surfaktantu inne niż samo γ_eq, czyli to, czym zajmuje się nasz projekt.
- c) Systematyczne błędy pomiaru: słupki ±1–2 mm są większe niż rozrzut punktów.

**To jest wskazówka, a nie wynik.** Warto ją jednak zapamiętać: jeśli (a) odpadnie, (b) staje się ciekawe dla hipotezy. Kierunek „surfaktant przesuwa skok dalej niż samo γ_eq” trzeba będzie porównać z przewidywaniami modelu z etapu 3.

## 5. Co zostało do zrobienia w etapie 2

- [ ] Klasyczny model Watsona z grawitacją i warunkiem pędu (wymaga H): dane z pomiarem H mają Mallik i in. (2026) oraz Mohajer i Li (2015).
- [ ] Pełne równanie (9) Bhagata i in. (2018): ODE na U_s(r) z ciśnieniem i h′, zamiast samego profilu Watsona.
- [ ] Drugi, niezależny zbiór danych do M2 (np. woda u Mallika i in. 2026, rys. 13b), żeby nie opierać się na jednej pracy.
- [ ] Sun i in. (2014): γ i stężenie SDBS.

## 6. Pytania sprawdzające

1. Dlaczego kryterium M2 trzeba było ustalić przed porównaniem z danymi?
2. Dlaczego w teście 2 stała C się skraca i czemu ten test jest mocniejszy niż samo porównanie R_j z danymi?
3. Dlaczego Q ≪ Q*_C oznacza, że grawitacja nie ma znaczenia? Co porównuje Q*_C?
4. Jak sprawdziłbyś, które z wyjaśnień a), b) i c) jest prawdziwe?

---

# Etap 2, dokończenie

## 7. Drugi, niezależny zbiór danych

**Zbiór B:** Mallik i in. (2026), arXiv:2609.22403v1, rys. 13(b), s. 24. Są to ich własne pomiary dla W2P 95/5 (5 punktów) i WG 8/7 (7 punktów), dysza 3 mm, własności z tabeli 1 (s. 6). Odczyt: `e2_03_digitalizacja_mallik2026.py` → `dane/mallik2026_fig13b.csv`.
- **Kontrola odczytu:** Mallik przenosi na swój wykres punkty SDBS Bhagata. Nasze dwa niezależne odczyty (z rys. 3a Bhagata i z rys. 13b Mallika) zgadzają się do **0,08 mm**.
- Wartości dla WG 8/7 wyglądają na zaokrąglone do 1 mm (7,01; 10,01; …), więc dochodzi niepewność ±0,5 mm.
- WG 8/7 ma lepkość 6 razy większą niż woda, więc to dobry test zależności od ν.

## 8. Pełne równanie (9) Bhagata i in. (2018)

Równanie odczytano z obrazu r. (8)–(9) (arXiv v1, s. 3) i zaimplementowano w `watson.py` (`promien_skoku_bhagat9`). Nasze uproszczenia: pomijamy dp/dr od krzywizny i wyrazy (ηh′)². Skok to miejsce, w którym mianownik D = 1 − 1/We − 1/Fr² spada do zera.
- **Test 1:** bez γ i g równanie musi dać dokładnie film Watsona. Wynik: max różnica **7·10⁻¹⁰** ✅
- **Test 2:** wynik nie zależy od progu zatrzymania. Przy D_stop = 10⁻² / 10⁻³ / 10⁻⁴ wychodzi R_j = 25,245 / 25,247 / 25,247 mm ✅
- Woda, 1 L/min: **25,25 mm**. Symulacja Mallika daje 25,3 mm, pomiar Bhagata ok. 26 mm.
- Uwaga: Duchesne i in. (2019) kwestionują właśnie wyraz z energią powierzchniową w tym równaniu. Implementujemy go, żeby odtworzyć model Bhagata, a nie dlatego, że uznajemy go za poprawny.

## 9. Wyniki: 3 modele × 2 zbiory (`e2_04`)

| Model | A: woda | A: WP95/5 | A: SDBS | B: W2P 95/5 | B: WG 8/7 |
|---|---|---|---|---|---|
| K1: We(ū) = 1 | 3,5% | 2,8% | 8,5% (−) | 3,5% | 2,3% |
| K3: 1/We + 1/Fr² = 1 | 4,2% | 3,5% | 3,0% (−) | 8,4% (+) | 7,3% (+) |
| B9: r. (9) Bhagata | 3,4% | 1,6% | 6,2% (−) | 5,9% | 5,5% |

**M2 jest spełnione dla wszystkich 3 modeli na obu zbiorach** (średni błąd < 10%; maksymalne błędy pojedynczych punktów dochodzą do 15%).
- Dane nie wskazują jednego najlepszego modelu. K1 wypada najlepiej na zbiorze B, a B9 na wodzie i WP z A.
- **SDBS jest niedoszacowany przez każdy model** (od −2,8% do −8,5%). To zgadza się z testem stosunku z punktu 4.
- WG 8/7 (lepkość 6 razy większa) pasuje do K1 z błędem 2,3%, co wspiera zależność R_j ∝ ν^(−1/4).

## 10. Klasyczne kryterium grawitacyjne (Watson 1964; Bush i Aristoff 2003) (`e2_05`)

Wzór (2.11) z Busha i Aristoffa (sprawdzony w PDF, s. 233) wymaga głębokości za skokiem H. Mallik i in. podają H = 3 mm (s. 18).

| H | Watson (grawitacja) W2P / WG | Bush i Aristoff (+ napięcie) W2P / WG |
|---|---|---|
| 2,5 mm | 21% / 23% | 18% / 14% |
| **3,0 mm** | **10,2% / 12,5%** | **7,2% / 5,4%** |
| 3,5 mm | 3,6% / 4,1% | 2,9% / 4,5% |

**Ważny, uczciwy wniosek:** model grawitacyjny z poprawką od napięcia też mieści się w 10%, jeśli podamy mu zmierzone H. Wynik jest jednak bardzo czuły na H: ±0,5 mm zmienia błąd o ok. ±10 punktów procentowych. **Te dane nie rozstrzygają sporu „grawitacja czy napięcie”.** Różnica jest inna: model kapilarny przewiduje R_j bez H, a grawitacyjny wymaga H jako danej wejściowej. To jest główny argument Bhagata i Mallika, ale nie dowód.

## 11. Stan etapu 2

- [x] Film Watsona + 3 kryteria kapilarne (K1, K2, K3)
- [x] Pełne r. (9) Bhagata (z uproszczeniami), testy zbieżności
- [x] Klasyczny model grawitacyjny Watsona oraz Busha i Aristoffa
- [x] Dwa niezależne zbiory danych, kontrola odczytu
- [x] **M2 spełnione**
- [ ] Sun i in. (2014), γ dla SDBS: nie znaleziono w sieci; potrzebny PDF od ciebie
- [ ] (opcjonalnie) dp/dr od krzywizny w r. (9)

**Decyzja na etap 3:** jako model bazowy dla surfaktantu bierzemy **K1 (We(ū) = 1) oraz B9 równolegle**. Mają najmniejsze błędy i różne założenia, więc jeśli efekt Da pojawi się w obu, będzie odporny na wybór kryterium.
