# Poprawki i rzeczy do weryfikacji w plan.md (stan: 2026-12-11)

Legenda: ✅ potwierdzone (pośrednio, w wynikach wyszukiwania) · ⚠️ do poprawy · ❓ niesprawdzone, trzeba przeczytać oryginał

## A. Harmonogram

1. ✅ **Termin aplikacji na MIT. ROZSTRZYGNIĘTE 2026-12-11:** matura w maju 2029, aplikacja jesienią 2028. Harmonogram z plan.md zostaje bez zmian.
2. ❓ **E(x)plory / ISEF / EUCYS.** Sprawdź w regulaminach limity wieku i to, czy po maturze (maj 2028) można jeszcze startować. Nie sprawdzałem tego.

## B. Bibliografia (punkt 9)

| Poz. | Stan | Uwagi |
|---|---|---|
| 1 Watson 1964 | ❓ | JFM 20, 481–499: zgodne z tym, co znam, ale niesprawdzone w oryginale |
| 2 Bohr i in. 1993 | ❓ | jw. |
| 3 Bush i Aristoff 2003 | ✅✅ | JFM 489, 229–238, DOI 10.1017/S0022112003005159. Sprawdzone w PDF (2026-12-11) |
| 4 Stanley i Du 2012 | ✅✅ | IPCSIT vol. 33, s. 7–12 (FDTT 2012, IACSIT Press). Sprawdzone w PDF (2026-12-11) |
| 5 Mohajer i Li 2015 | ✅ | **Phys. Fluids 27, 117102 (2015)**, „Circular hydraulic jump on finite surfaces with capillary limit” (cytowane w Bhagat i Linden 2020). Mierzyli wodę i roztwór wody z surfaktantem |
| 6 Bhagat i in. 2018 | ✅✅ arXiv v1 | JFM 851, R5; arXiv:1712.04255 |
| 7 Duchesne i in. 2019 | ✅✅ arXiv v3 | Phys. Rev. Fluids 4, 084001; arXiv:1903.11495 |
| 8 Bhagat i Linden 2020 | ✅/❓ | JFM, online 5.06.2020; repozytorium Cambridge podaje tom 896; numer artykułu do sprawdzenia; arXiv:1812.09210 |
| 9 Bhagat, Wilson, Linden 2021 | ✅✅ arXiv v3 | arXiv:2010.04107 (v3, 5.07.2021). Sprawdzić, czy ukazał się w czasopiśmie |
| 10 Duchesne i Limat 2022 | ✅✅ arXiv v1 | JFM, online 28.02.2022; arXiv:2112.09538; tom i numer do sprawdzenia |
| 11 Mallik i in. 2026 | ✅✅ przeczytane | arXiv:2609.22403. Według fragmentów z wyszukiwarki: 203 promienie zmierzone i 19 z symulacji; wspomina wzrost R_j po dodaniu surfaktantu i liczy 17% dla swojego porównania woda–surfaktant. **To najbliższa praca. Przeczytać w pierwszej kolejności** |
| 12 Ward i Tordai 1946 | ❓ | |
| 13 Craster i Matar 2009 | ❓ | Rev. Mod. Phys. 81, 1131 (z pamięci, sprawdzić) |
| nowa | ❓ | Do dodania: przegląd kinetyki adsorpcji, np. Chang i Franses (1995), Colloids Surf. A 100, 1–45 (z pamięci, sprawdzić) |

## C. Twierdzenia w tabeli „Tło” (punkt 2)

1. ✅ **Bush i Aristoff.** Potwierdzone w PDF (2026-12-11). Uwaga: cytat jest na **s. 236**, a nie 237. Dokładny cytat jest w przypisie ¹ w plan.md.
2. ✅/⚠️ **Stanley i Du.** Potwierdzone w PDF: model równowagowy (Szyszkowski, stałe stężenie w objętości), bez kinetyki adsorpcji. **Ale** mają już usztywnienie powierzchni i bilans naprężenia Marangoniego (przypis ² w plan.md). Nowością projektu jest więc sprzężenie kinetyki z przepływem, a nie sam Marangoni. Ich dane (rys. 3: r_j i r_i w funkcji stężenia) to kandydat do porównania z modelem; odczytać WebPlotDigitizerem.
3. ⚠️ **Mallik i in. 2026: „brak dynamicznego napięcia, adsorpcji i Marangoniego”.** Niesprawdzone, a praca wprost wspomina surfaktant. Przeczytać przed wysłaniem e-maila.
4. ✅✅ **Wzór Bhagata, sprawdzone w PDF.** Stała C różni się między pracami (0,264–0,289); szczegóły w przypisie ³ w plan.md. Pierwotna notatka: Według Bhagat, Wilson, Linden (2021) R_j = 0,2705 · Q^(3/4) ρ^(1/4) ν^(−1/4) γ^(−1/4), a kryterium to 1/We + 1/Fr² = 1. Duchesne i in. (2019) piszą o nim jako o „≈ 1” i twierdzą, że daje tylko górne ograniczenie R_j. Definicje We i Fr różnią się między pracami o czynnik C₂ = ∫₀¹ f² dη. **Sprawdzić w oryginale 2018 przed etapem 2.**

## D. Fizyka i metoda (punkt 4)

0. ⚠️ **Hipoteza, punkt 3** (Marangoni przesuwa skok do środka) jest w napięciu z obserwacją Stanleya i Du, którzy przy rosnącym stężeniu widzą „slight outward shift” skoku (s. 11). To nie obala hipotezy, bo u nich nie zmieniano Da, ale trzeba o tym wspomnieć i sprawdzić, czy model odtworzy kierunek przesunięcia.

1. ⚠️ **Profil prędkości.** Rozwiązanie Watsona zakłada swobodną powierzchnię bez naprężeń. Przy silnym efekcie Marangoniego powierzchnia może być prawie nieruchoma. Profil w metodzie Pohlhausena musi więc mieć parametr opisujący prędkość powierzchni u_s (od „swobodna” do „sztywna”). Bez tego Marangoni w modelu nic nie zmieni.
2. ⚠️ **Równanie stanu dla surfaktantów jonowych.** SDS i SDBS to surfaktanty jonowe. W literaturze chemii powierzchni wyraz RTΓ_∞ ma dla nich zwykle czynnik n = 2 (bez dodatku soli). Triton X-100 jest niejonowy (n = 1). Do potwierdzenia w źródle.
3. ⚠️ **Kinetyka: Langmuir czy dyfuzja?** Dla wielu surfaktantów (często podaje się tak dla SDS) adsorpcja jest ograniczona dyfuzją. „Wariant 2” (Ward–Tordai) może więc być wariantem głównym. Decyzję podejmiemy po zebraniu danych o dynamicznym napięciu.
4. ⚠️ **Bilans Γ.** Brakuje w nim dyfuzji powierzchniowej i ubywania surfaktantu z cienkiego filmu. Uzasadnić oszacowaniem, że oba efekty są małe, albo je dodać.
5. ⚠️ **Warunek początkowy t₀ = H/U.** Pomija przyspieszanie strumienia przez grawitację i silne rozciąganie powierzchni w miejscu uderzenia, które rozrzedza Γ. Opisać jako założenie i sprawdzić wrażliwość wyniku.
6. ⚠️ **Definicja Da.** τ_film zależy od R_j, którego szukamy. Do definicji Da trzeba użyć skali znanej z góry, np. R_Bhagat / U_strumienia.

## E. Praktyczne

1. ⚠️ Z tego środowiska nie da się otworzyć arxiv.org ani stron MIT. Żeby spełnić zasadę „sprawdź wzór w źródle”, wgraj PDF-y (najpierw 6, 7, 9, 11, 4) albo odblokuj domeny.
2. Wysłanie e-maila do Bhagata proponuję przesunąć na moment **po** przeczytaniu Mallika i in. (2026) oraz Stanleya i Du (2012). Pytanie będzie wtedy konkretniejsze, a odpowiedź bardziej prawdopodobna.

## F. Nowe po lekturze prac 6, 7, 9, 10, 11 (2026-12-11)

1. ⚠️ **Rozrzut stałej C (0,264–0,289) jest porównywalny z progiem M2 (10%).** M2 sprawdzamy na danych pomiarowych, a definicję We raportujemy jako decyzję modelową.
2. ⚠️ **Bhagat i in. 2018 nie mierzyli γ dla SDBS:** 38 mN/m pochodzi z literatury (Sun i in. 2014). Stężenia nie podano. Wniosek: dane SDBS nie nadają się do testowania Da, bo nie znamy stężenia, a więc i kinetyki. Do testu potrzebne są dane z podanym stężeniem (np. Stanley i Du w mL/L, Mohajer i Li do sprawdzenia).
3. ✅ Mallik i in. 2026: γ stałe, brak Marangoniego i kinetyki. Luka w plan.md potwierdzona dla tej pracy.
4. Wersje arXiv mogą różnić się od wersji opublikowanych w czasopismach. Przed cytowaniem w artykule sprawdzić wersje JFM i PRF.
