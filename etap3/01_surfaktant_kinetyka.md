# Etap 3a: surfaktant z kinetyką Langmuira (bez Marangoniego)

Data: 2026-12-11. Kod: `surfaktant.py` (moduł), `e3_01_testy_graniczne.py`, `e3_02_mapa_Da.py`, `e3_03_spojnosc_marangoni.py`. Wyniki liczbowe są w `wykresy/e3_0*_wynik.txt`.

**Wszystkie liczby poniżej pochodzą z modelu, nie z pomiaru.** Przypadek przykładowy to woda (ρ = 1000 kg/m³, ν = 1,002·10⁻⁶ m²/s), γ0 = 72 mN/m, γ_eq = 38 mN/m (SDBS, Bhagat i in. 2018, tab. 1), Q = 1 L/min, d₀ = 2 mm. Parametrów kinetycznych prawdziwego surfaktantu jeszcze **nie mamy**, dlatego wynik jest mapą w funkcji Da, a nie jedną liczbą.

---

## 1. Model w czterech krokach

**(1) Przepływ** to film Watsona z etapu 2, bez zmian. W 3a surfaktant zmienia tylko γ w kryterium skoku i nie zmienia prędkości. Prędkość powierzchni:
- dla a ≤ r < r_bl (strefa nielepka) U_s = U_jet = 5,31 m/s;
- dla r ≥ r_bl U_s = U(r) Watsona.

Tu a = d₀/2 = 1 mm, czyli promień strumienia. Od tego miejsca śledzimy powierzchnię.

**(2) Bilans surfaktantu na powierzchni** (stan ustalony, bez dyfuzji wzdłuż powierzchni):

  d(r·U_s·θ)/dr = r·(θ_eq − θ)/τ_ads,  gdzie θ = Γ/Γ∞.

- Lewa strona to zmiana strumienia surfaktantu niesionego przez powierzchnię.
- Prawa strona to dopływ z objętości. Jest to ta sama kinetyka Langmuira co w `etap1/e1_01`, tylko czas t zastąpiono drogą r (dt = dr/U_s).

**(3) Równanie stanu** (Szyszkowski/Langmuir, jak w e1_01): γ = γ0 + nRTΓ∞·ln(1 − θ). Stałą nRTΓ∞ dobieramy tak, żeby γ(θ_eq) = γ_eq.

**(4) Liczba Damköhlera:** Da = τ_film/τ_ads.
- τ_film to czas przelotu powierzchni od r = a do R_eq. Wynosi 14,2 ms.
- R_eq = 29,15 mm to promień skoku przy γ = γ_eq wszędzie (etap 2, K1).
- Da definiujemy z góry, a nie przez wynik, który liczymy, więc nie ma błędnego koła.

**Skok:** to samo kryterium co w etapie 2, ale z lokalnym γ(r):
- K1: ρ(C1·U)²h/γ(r) = 1 (główne);
- K2: C2·ρU²h/γ(r) = 1 (wariant).

**Zmiana decyzji z etapu 2:** miało być „K1 i B9 równolegle”. B9, czyli r. (9) Bhagata, to bilans pędu. Gdy γ zależy od r, w bilansie pojawia się człon dγ/dr, a to jest właśnie naprężenie Marangoniego. Wstawienie lokalnego γ do B9 bez tego członu byłoby niespójne. Dlatego B9 przechodzi do 3b, a w 3a liczymy dwa kryteria algebraiczne: K1 i K2.

**Nieznane parametry i jak je traktujemy:**
- θ_eq: skanujemy 0,5 / 0,9 / 0,99.
- θ_in (pokrycie powierzchni strumienia przy uderzeniu): dwa skrajne przypadki, 0 (powierzchnia świeża) i θ_eq (strumień zdążył się nasycić).

## 2. Testy (`e3_01`), wykonane przed oglądaniem wyników

| Test | Wynik |
|---|---|
| T1. Przypadek graniczny 1: Da → ∞ daje R → R_eq | R_eq jest identyczne z etapem 2 (różnica 0). R_j/R_eq − 1 = 2·10⁻³, 2·10⁻⁴, 2·10⁻⁵ dla Da = 10², 10³, 10⁴, czyli maleje jak 1/Da ✅ |
| T2. Przypadek graniczny 2: nierozpuszczalny (Da = 0), r·U_s·θ = const | błąd ≤ 4·10⁻¹¹ ✅ |
| T3. Dowolne Da: rozwiązanie numeryczne vs dokładne (czynnik całkujący) | błąd ≤ 4·10⁻¹¹ dla Da = 0,1; 1; 10 ✅ |
| T4. Zbieżność R_j przy rtol od 10⁻⁶ do 10⁻¹² | 25,984785 mm, wszystkie cyfry stałe ✅ |
| T5. Da = 0, θ_in = 0 (czysta woda) | 24,3888 mm, identyczne z etapem 2 ✅ |

Ciekawostka z T1: przy dużym, ale skończonym Da skok jest **dalej** niż R_eq (znak +). Wyjaśnia to punkt 3.

## 3. Odpowiedź na pytanie B z etapu 1: dlaczego surfaktant gromadzi się przy skoku

Wykres `wykresy/e3_02_profile.png`, lewy panel, pokazuje r·U_s(r). Ta wielkość mówi, czy dany kawałek powierzchni się rozciąga, czy kurczy.
- Od a do ok. 11,5 mm r·U_s **rośnie** 9 razy. Powierzchnia się rozciąga i surfaktant się rozrzedza.
- Od 11,5 mm do R_eq ≈ 29 mm r·U_s **maleje** 2,4 razy. Powierzchnia jest ściskana, bo film przed skokiem zwalnia szybciej, niż rośnie obwód. Surfaktant się zagęszcza.

Maksimum leży w r = (l³/2)^{1/3}, co wynika wprost ze wzoru U ∝ 1/(r³+l³). Wniosek: nawet bez Marangoniego i bez skoku sama kinematyka filmu Watsona zagęszcza surfaktant przed skokiem.

## 4. Mapa R_j(Da) (`wykresy/e3_02_mapa_Da.png`)

R_j/R_eq dla K1. Kolumny to Da. Pełna tabela jest w `e3_02_wynik.txt`. NaN oznacza, że model wyszedł poza zakres (patrz punkt 5).

| θ_in | θ_eq | 0,01 | 0,1 | 0,32 | 1 | 3,2 | 10 | 100 | 1000 |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0,5 | 0,837 | 0,843 | 0,860 | 0,940 | 1,087 | 1,024 | 1,002 | 1,000 |
| 0 | 0,9 | 0,837 | 0,840 | 0,849 | 0,891 | NaN | NaN | 1,006 | 1,001 |
| 0 | 0,99 | 0,837 | 0,839 | 0,843 | 0,863 | NaN | NaN | NaN | 1,003 |
| θ_eq | 0,5 | 0,856 | 0,863 | 0,883 | 0,996 | 1,090 | 1,024 | 1,002 | 1,000 |

Dla porównania: czysta woda daje R_0/R_eq = 0,837.

Co z tego wynika:
1. **Da ≪ 1** (surfaktant za wolny): R_j → R_0, czyli wynik dla czystej wody, mimo że w butelce jest roztwór o γ_eq = 38 mN/m. Pomiar γ tensjometrem nie wystarcza, żeby przewidzieć skok.
2. **Da ≫ 1:** R_j → R_eq, czyli to, co w etapie 2 dało zgodność z danymi Bhagata.
3. **Przejście** zachodzi w okolicy Da ≈ 0,3–3. To jest przewidywanie hipotezy z plan.md, teraz policzone.
4. **Przestrzelenie (nowe, nieplanowane):** dla Da ≈ 1–100 surfaktant nie nadąża z desorpcją, a powierzchnia przed skokiem jest ściskana (punkt 3). Dlatego θ > θ_eq i lokalnie γ < γ_eq. Skok jest wtedy *dalej* niż w równowadze, nawet o 9–12% dla θ_eq = 0,5. R_j(Da) jest **niemonotoniczne**. Krzyżyki na wykresie oznaczają punkty, w których przed skokiem γ_min < γ_eq.
5. K1 i K2 dają prawie te same krzywe. Wniosek nie zależy od wyboru kryterium.

## 5. Krytycznie: czego ten model NIE umie

**(a) Langmuir + ściskanie daje θ > 1.**
- Dla θ_eq ≥ 0,9 i Da ≈ 1,5–150 powierzchnia jest ściskana szybciej, niż surfaktant desorbuje, i θ przekracza 1. To fizycznie niemożliwe, bo nie da się mieć więcej niż jednej pełnej warstwy.
- Model Langmuira ogranicza tylko adsorpcję (człon 1 − θ), a nie ściskanie.
- Dodatkowo równanie Szyszkowskiego daje γ ≤ 0 już przy θ ≈ 0,992 (dla θ_eq = 0,9).
- W tych miejscach kod zwraca NaN, zamiast podawać liczbę. **Najciekawszy zakres Da jest właśnie tam, gdzie prosty model się psuje.**
- Do etapu 3b potrzebne jest lepsze równanie stanu lub ograniczenie (np. Frumkin, γ ≥ γ_min, zapadanie warstwy). To zadanie literaturowe.

**(b) Pominięcie Marangoniego nie jest spójne dla Da ~ 1** (`e3_03`).
- Porównujemy S = |dγ/dr| / (μ·c·U/h), czyli stosunek naprężenia Marangoniego do naprężenia lepkiego przy dnie.
- Dla Da ≤ 0,1 oraz Da ≥ 30: S ≤ 0,08, więc 3a jest spójne.
- Dla Da ≈ 1–3: **S = 0,3–0,66** przy r ≈ 25–29 mm, czyli tuż przed skokiem.
- Gradient γ jest tu skierowany tak (γ maleje na zewnątrz), że Marangoni ciągnie powierzchnię **do środka**. Hamuje ją, czyli usztywnia powierzchnię, jak u Stanleya i Du (2012).
- Przestrzelenie z punktu 4.4 może więc w 3b zmaleć albo zmienić znak. **Nie wolno go jeszcze ogłaszać jako wyniku.** To hipoteza do sprawdzenia w 3b.

**(c) Dopływ z objętości.**
- Założyliśmy, że pod powierzchnią stężenie jest zawsze takie jak w butelce (kinetyka, nie dyfuzja).
- Szacunek: czas dyfuzji przez grubość filmu h ≈ 0,1–0,5 mm wynosi h²/D. Dla D rzędu 10⁻¹⁰–10⁻⁹ m²/s to sekundy, a τ_film = 14 ms. **Te wartości D to rząd wielkości, który trzeba jeszcze potwierdzić źródłem.**
- Wobec tego dopływ może być ograniczony dyfuzją (model Ward–Tordai). Da wtedy nie jest stałą materiałową, tylko zależy też od D i c. Wariant do 3b lub 4.

**(d) Strefa uderzenia (r < r_bl)** jest potraktowana grubo: U_s = U_jet. θ_in jest nieznane. Widać to na mapie: θ_in przesuwa krzywe przy Da ~ 1 o kilka procent.

## 6. Związek z danymi z etapu 2 (spekulacja, oznaczona jako taka)

W etapie 2 każdy model **zaniżał** R_j dla SDBS o 3–9%, a test γ^(−1/4) sugerował „efektywne” γ ≈ 27 mN/m < 38 mN/m. Przestrzelenie z punktu 4.4 daje dokładnie taki znak: skok dalej, niż wynika z γ_eq.

To jednak **tylko zgodność znaku**:
- nie znamy Da dla SDBS u Bhagata;
- nie znamy stężenia;
- punkt 5b mówi, że Marangoni może to zmienić.

Do sprawdzenia w 3b i 4. Nie wolno tego pisać jako „wyjaśnienia”.

## 7. Status etapu 3a (plan.md)

- [x] Przypadek graniczny 1 ✅
- [x] Przypadek graniczny 2 ✅
- [x] Kinetyka Langmuira → γ(r) → R_j (K1, K2), bez Marangoniego ✅. Ward–Tordai przeniesione do 3b/4 (punkt 5c).
- [ ] **Parametry kinetyczne** (k_a, k_d, Γ∞, CMC) dla SDS, SDBS, Tritonu X-100, każdy ze źródłem. **Zadanie dla Ciebie.** Punkt startowy do sprawdzenia: przegląd C.-H. Chang i E. I. Franses (1995), *Colloids and Surfaces A* 100, 1–45, „Adsorption dynamics of surfactants at the air/water interface…”. Dane bibliograficzne podaję z pamięci i trzeba je potwierdzić. Liczby bierzemy tylko z tabel, które sam przeczytasz.
- [x] Wykres R_j/R_eq(Da) (wersja robocza). Podsumowanie na 1 stronę: po zebraniu parametrów.

## 8. Pytania kontrolne

1. Dlaczego r·U_s, a nie samo U_s, decyduje o tym, czy surfaktant się zagęszcza? Narysuj pierścień powierzchni w r i r + dr i policz, co dzieje się z jego polem.
2. Dlaczego przy Da → 0 skok wygląda jak dla czystej wody, choć tensjometr pokazuje 38 mN/m? Co dokładnie mierzy tensjometr?
3. Test T1 dał R_j/R_eq − 1 ∝ 1/Da ze znakiem +. Wyprowadź na kartce przybliżenie θ ≈ θ_eq·(1 − τ_ads·(rU_s)′/r) i powiedz, skąd znak.
4. Dlaczego zwrócenie NaN jest uczciwsze niż „przycięcie” θ do 0,999? Co by się stało z wykresem, gdybyśmy przycięli?
5. Jury pyta: „Pokazujecie niemonotoniczne R_j(Da). Czy to odkrycie?”. Co odpowiesz, uwzględniając S = 0,66 z punktu 5b?
