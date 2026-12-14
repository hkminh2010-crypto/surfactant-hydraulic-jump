# Etap 3c: dyfuzja w filmie (Ward–Tordai), wariant główny

Data: 2026-12-11. Kod: `dyfuzja.py` (moduł), `e3_08_rownanie_stanu_sds.py` (równanie stanu SDS), `e3_09_testy_dyfuzja.py` (testy), `e3_10_dyfuzja_wyniki.py` (wyniki). Liczby: `wykresy/e3_08…e3_10*.txt`, wykresy `e3_08_rownanie_stanu_sds.png`, `e3_10_dyfuzja.png`.

**To są wyniki modelu, nie pomiary.** Wszystkie parametry SDS mają źródła (tabela `parametry/parametry_surfaktantow.csv`). Dla Tritonu nie mamy zweryfikowanego D, więc pokazuję tylko skan.

---

## Zmiana 1: równanie stanu SDS (zanim cokolwiek policzyliśmy)

**Co się zmieniło.** Rubio i in. (2026, s. 10) podają dla SDS Γ∞ = 3,9 µmol/m² i L_d = 0,037 mm. Gdy wstawiłem te liczby do ich własnego wzoru (4.1), krzywa γ(c) **nie przechodzi przez ich punkty z rys. 5a**: średni błąd wynosi 10 mN/m, a przy CMC wychodzi 30 zamiast ok. 38 mN/m. Odczytałem więc automatycznie 16 punktów SDS z rys. 5a (dane Tajimy 1970, przytoczone przez autorów) i sprawdziłem cztery warianty:

| Wariant | n | Γ∞ [µmol/m²] | K [m³/mol] | błąd RMS [mN/m] | γ(CMC) |
|---|---|---|---|---|---|
| A: liczby z pracy | 1 | 3,9 | 9,49 | **10,1** | 29,9 |
| B: dopasowane K | 1 | 3,9 | 2,38 | 3,2 | 42,9 |
| **C: dopasowane K, n = 2** | 2 | 3,9 | **0,644** | **1,5** | 36,7 |
| D: dopasowane Γ∞ i K | 1 | 11,9 (!) | 0,331 | 1,2 | 33,5 |

**Dlaczego wariant C.** SDS to sól. W wodzie bez dodatku soli na powierzchnię „wchodzi” jon dodecylosiarczanowy razem ze swoim przeciwjonem Na⁺, dlatego w równaniu Gibbsa jest czynnik n = 2. Wariant D pasuje minimalnie lepiej, ale wymaga Γ∞ trzy razy większego niż zmierzone (3,9–4,0 µmol/m² w dwóch niezależnych źródłach), co jest fizycznie nie do przyjęcia. Autorzy sami piszą, że SDS nie spełnia ściśle modelu Langmuira i że dla SDS nie używają swojego modelu; na rys. 5a nie narysowali dla SDS krzywej.

**Skąd 35,8 i 34,2 mN/m.** Podpis rys. 4 (s. 9) mówi, że to wartości równowagowe z **innej pracy i innej metody** (Varghese i in. 2024, tensjometr pęcherzykowy), a dla SDS przy c/CMC = 1,3. Dla Tritonu model daje przy CMC 29,1 mN/m, a punkty z rys. 5a mają 29–30 mN/m, więc **dla Tritonu nie ma rozbieżności z danymi Rubio**. 34,2 mN/m u Varghese to różnica między laboratoriami (czystość, metoda), a nie błąd modelu. Dla SDS rozbieżność brała się głównie ze złych parametrów (wariant A). Po poprawce: 36,7 mN/m (model) vs ok. 38 (Tajima) vs 35,8 (Varghese, powyżej CMC).

**Skutek uboczny.** Z poprawionym równaniem SDS przy 0,5–4 mM pokrywa powierzchnię w 24–72%, a nie w 83–97%. Czas dyfuzji spada z 25–80 ms do **1–7 ms**. Mój wcześniejszy szacunek „SDS ma Da ~ 1” był więc oparty na złych parametrach i jest **nieaktualny**.

## Zmiana 2: dyfuzja zamiast „stałego stężenia pod powierzchnią”

**Co było.** W 3a/3b zakładaliśmy, że tuż pod powierzchnią zawsze jest stężenie z butelki, c_b, a jedynym hamulcem jest szybkość „przyklejania się” cząsteczek (k_a).

**Co jest teraz.** Cząsteczki najpierw muszą **dopłynąć dyfuzją** z głębi cieczy. Gdy powierzchnia „zjada” surfaktant, pod nią robi się warstwa uboższa (zubożona), a nowe cząsteczki dochodzą coraz wolniej. Śledzę jeden kawałek powierzchni od uderzenia strumienia do skoku i liczę:
1. **dyfuzję w głąb** (ok. 10–50 µm pod powierzchnią, siatka 160 węzłów);
2. **rozciąganie i ściskanie powierzchni**: przy uderzeniu pole kawałka rośnie 9 razy, więc robi się „świeże”, a przed skokiem maleje 2,4 razy. Przy rozciąganiu ciecz napływa z dołu, przy ściskaniu odpływa w dół;
3. **szybką kinetykę**: powierzchnia jest w równowadze z cieczą tuż pod nią. To przypadek najkorzystniejszy dla adsorpcji, a k_a nie jest potrzebne. Tak samo robią Rubio i in. (2026);
4. skok wyznaczam kryterium K1 z lokalnym γ, jak wcześniej.

**Dlaczego.** Szacunek z poprzedniego kroku pokazał, że dla Tritonu „głębokość zubożenia” δ = Γ/c (13–600 µm) jest porównywalna z grubością filmu. Bez dyfuzji model zakładał coś, co prawie na pewno nie jest prawdą.

**Uproszczenia (świadome).** Film Watsona bez Marangoniego; potem sprawdzam, że to w porządku (punkt 4). Warstwa dyfuzyjna cienka w porównaniu z h (sprawdzone: 10–14 µm wobec h = 165–220 µm). Tylko roztwory poniżej CMC (bez miceli).

## 3. Testy (`e3_09`)

| Test | Wynik |
|---|---|
| T1. Klasyczne rozwiązanie Ward–Tordai (nieruchoma powierzchnia, izoterma liniowa) | błąd 3·10⁻⁴ ✅ |
| T2. D → ∞ daje R → R_eq | −6·10⁻⁵ i −2·10⁻⁵ ✅ |
| T3. D → 0, strumień nasycony = surfaktant nierozpuszczalny z 3a | 24,5484 vs 24,5477 mm ✅ |
| T4. D → 0, świeża powierzchnia = czysta woda | 24,3895 vs 24,3888 mm ✅ |
| T5. Zbieżność (N = 40/80/160, głębokość 8/12/16) | 25,225 / 25,241 / 25,248 mm; głębokość ±0,01 mm. Błąd siatki ok. 0,05% ✅ |

## 4. Wyniki

**SDS** (Q = 1 L/min, d₀ = 2 mm, poniżej CMC):

| c [mM] | R_0/R_eq (czysta woda) | R_j/R_eq, świeża pow. | R_j/R_eq, nasycony strumień | Marangoni τ_M/τ_w |
|---|---|---|---|---|
| 0,1 | 0,995 | 0,998 | 0,999 | 0,004 |
| 1,06 | 0,958 | **0,994** | 0,997 | 0,035 |
| 4,08 | 0,887 | 1,001 | 1,003 | 0,027 |
| 8 | 0,830 | 1,003 | 1,005 | 0,039 |

- **SDS jest „szybki”:** skok różni się od równowagowego o ≤ 0,6% przy Q = 1 L/min (≤ 2% przy Q = 0,5 L/min). To **mniej niż rozrzut pomiarów** (~3% u Bhagata). Przewidywanie: w takim eksperymencie SDS zachowa się tak, jak każe tensjometr.
- Marangoni jest do pominięcia (≤ 4% naprężenia przy dnie), więc model bez niego jest tu spójny.

**Triton X-100** (skan D = 10⁻¹⁰ … 10⁻⁹ m²/s, bo D nieznane):

- R_j/R_eq = 0,94 (0,005 mM) … **0,78–0,79 (CMC)**, czyli **prawie dokładnie jak czysta woda** (różnica od R_0 ≤ 1,4%).
- Wynik prawie nie zależy od D: dziesięciokrotna zmiana D zmienia R o < 1%. Nie zależy też od tego, czy strumień był nasycony przed uderzeniem (≤ 1%), bo uderzenie i tak rozciąga powierzchnię 9 razy.
- Dlaczego: żeby pokryć powierzchnię, Triton musi zebrać cząsteczki z warstwy grubości Γ/c ≈ 13–600 µm, a w 14 ms dyfuzja sięga tylko kilka µm.

**Co to znaczy dla hipotezy (ostrożnie):** przy tym samym γ z tensjometru (np. ok. 45 mN/m: SDS ok. 4 mM, Triton ok. 0,03 mM) model przewiduje, że skok dla SDS będzie taki jak w równowadze, a dla Tritonu taki jak dla czystej wody, czyli o ok. 13% mniejszy. To **konkretna, sprawdzalna prognoza**: para szybki/wolny, dokładnie taka, jaką wybrałeś.

## 5. Krytycznie

1. **Triton: brak zweryfikowanego D.** Na szczęście wynik jest na nie mało czuły.
2. **Szybka kinetyka to założenie najkorzystniejsze dla adsorpcji.** Prawdziwe skończone k_a może tylko spowolnić adsorpcję. Dla Tritonu wniosek „jak czysta woda” jest więc odporny. Dla SDS skończone k_a mogłoby powiększyć efekt ponad 0,6%; tego jeszcze nie wiemy.
3. Równanie stanu SDS to **nasze dopasowanie** do odczytanych punktów (n = 2), a nie liczba z literatury. Temperatury nie podaje żadne źródło (przyjęto 25 °C).
4. Kryterium skoku K1 z lokalnym γ (jak w etapie 2/3a); strefa uderzenia potraktowana prosto.
5. Prognoza „Triton = czysta woda” jest sprzeczna z intuicją „surfaktant poszerza skok”. Pomiary Busha i Aristoffa (poszerzenie ~20%) dotyczyły innego surfaktantu i innych warunków, więc trzeba sprawdzić, jakiego. Dane Mohajera i Li albo odpowiedź Bhagata mogą to zweryfikować.

## 6. Literatura: stan

- **D dla Tritonu:** kandydaci tylko z opisu wyszukiwarki: 2,6·10⁻¹⁰ m²/s ([arXiv 2105.12361](https://arxiv.org/abs/2105.12361)), 4·10⁻¹⁰ m²/s ([arXiv 1008.1230](https://arxiv.org/abs/1008.1230)). Status NIEZWERYFIKOWANE; potrzebne PDF-y.
- **Chang i Franses (1995):** DOI 10.1016/0927-7757(94)03061-4. Otwartego PDF-u nie znalazłem (Elsevier, płatny). Droga: biblioteka uczelni albo prośba do autora. Otwarta alternatywa: przeglądy Diamant i Andelman (arXiv [cond-mat/9803366](https://arxiv.org/abs/cond-mat/9803366), [cond-mat/0007146](https://arxiv.org/abs/cond-mat/0007146)). Nie wiem jeszcze, czy zawierają k_a dla SDS/Tritonu na granicy powietrze/woda.
- Po wyniku punktu 4 k_a jest **mniej pilne** (patrz 5.2). Ważniejsze stało się D dla Tritonu i eksperyment ze skokiem przy znanym stężeniu.

## 7. Pytania kontrolne

1. Dlaczego dla surfaktantu jonowego bez soli w równaniu Gibbsa pojawia się n = 2? Co by się zmieniło po dodaniu dużo NaCl?
2. Policz na kartce δ = Γ_eq/c dla SDS przy 1 mM i dla Tritonu przy 0,03 mM. Porównaj z √(D·τ_film). Który surfaktant „zdąży”?
3. Dlaczego wynik dla Tritonu prawie nie zależy od D, choć to D steruje dyfuzją? (Wskazówka: porównaj, jak daleko sięga dyfuzja, z tym, jak daleko musiałaby sięgnąć.)
4. Dlaczego założenie szybkiej kinetyki daje dla Tritonu ograniczenie z jednej strony (najlepszy przypadek) i czemu to wzmacnia wniosek?
5. Zaprojektuj (na papierze) eksperyment rozstrzygający hipotezę parą SDS/Triton przy tym samym γ_eq. Co zmierzysz, ile powtórzeń, jaka różnica jest do wykrycia?

---

## 8. Uzupełnienie: D dla Tritonu zweryfikowane (2026-12-11)

Obie wartości są sprawdzone w PDF-ach. To **cytaty wtórne**, a nie pomiary tych autorów:

- **2,6·10⁻¹⁰ m²/s**: Quetzeri-Santiago i in. 2021, arXiv 2105.12361v1, s. 9, rozdz. 4.1, pod r. (4.1). Powołują się na Bobylev i in. 2019 oraz Ferri i Stebe 2000. Literówka w PDF: D oznaczone symbolem δ. Ta sama praca podaje Γ∞ = 2,9 µmol/m² i K = 1,5·10³ m³/mol. To niezależne potwierdzenie naszych wartości z Rubio i in. (3,03 µmol/m² i 1264 m³/mol; różnice 4% i 19%).
- **4·10⁻¹⁰ m²/s** („4 × 10⁻⁶ cm²/s”): Ritacco, Langevin, Diamant, Andelman 2010, arXiv 1008.1230v2, s. 3, „Materials and Methods”. Wartość podana bez źródła i użyta tylko do kalibracji aparatu. Sama praca dotyczy DTAB.

Obliczenia z tymi wartościami (`e3_11_triton_D_zweryfikowane.py`, `wykresy/e3_11_wynik.txt`) potwierdzają skan: Triton daje R_j/R_0 = 1,000–1,010 oraz R_j/R_eq = 0,78 (1 L/min) i 0,74 (warunki Stanleya i Du) przy CMC. Wynik jest taki sam dla obu zestawów Γ∞/K.

Ciekawostka zgodna z naszym wnioskiem: Quetzeri-Santiago i in. (s. 9–10) sami szacują, że w czasie ~0,5 ms Triton „nie zdąży”, i przyjmują dla niego **napięcie dynamiczne równe napięciu wody**.
