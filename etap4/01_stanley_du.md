# Etap 4, krok 1: czy model wyjaśnia kierunek przesunięcia skoku u Stanleya i Du?

Data: 2026-12-11. Kod: `e4_01_stanley_du_kierunek.py`, `e4_02_wykres_stanley_du.py`, `../etap3/e3_11_triton_D_zweryfikowane.py`. Dane: `stanley_du_rys3_rj.csv` (odczyt ręczny z rys. 3). Wykres: `wykresy/e4_02_stanley_du.png`.

## 1. Co dokładnie widzą Stanley i Du (PDF sprawdzony)

Źródło: Stanley i Du 2012, IPCSIT vol. 33, s. 7–12.

- **Układ** (s. 10–11): rura 7,2 mm, 11 cm nad płytą, Re < 8000, stałe Q, skok ok. 3 cm. Płyn do naczyń dodawano co 5 mL, a wodę wymieniano po każdej serii.
- **Brak w pracy:** Q, γ roztworów, skład płynu, temperatura.
- **Rys. 3** (s. 11), mój odczyt, ±0,03 cm:
  - przy 0 mL/L r_j ≈ 3,04 cm;
  - przy 0,4–0,7 mL/L r_j spada do ok. 2,65 cm;
  - od 0,7 do 4,4 mL/L r_j rośnie łagodnie do 3,00 cm (**+13%**);
  - pierścień zmarszczek r_i przesuwa się w tym czasie **do środka** (2,3 → 1,7 cm).
- **Autorzy** (s. 11): „slight outward shift” tłumaczą poprawką od napięcia powierzchniowego Busha. Ich dane dla czystej wody są według nich niepewne (pęcherzyki, słabe zwilżanie).

## 2. Czy nasz model pasuje do ich warunków?

`e4_01`: żeby czysta woda dała skok 3 cm, potrzeba Q ≈ 1,35–1,5 L/min. To mieści się w ich warunku Re < 8000. Strumień przy uderzeniu ma ok. 4,3 mm, bo przyspiesza w spadku 11 cm. W miejscu skoku 1/Fr² ≈ 0,005, a 1/We ≈ 1. **Skok jest więc wyznaczony przez napięcie powierzchniowe, nie przez grawitację**, czyli tak samo jak u Bhagata. Nasze kryterium K1/B9 ma tu zastosowanie.

## 3. Odpowiedź: kierunek TAK, mechanizm częściowo, liczby NIE

**Kierunek „na zewnątrz” przy rosnącym stężeniu model wyjaśnia.** Mniejsze γ oznacza słabszy „hamulec” napięcia powierzchniowego, więc film musi bardziej zwolnić, zanim nastąpi skok, a skok wypada dalej. W ich geometrii obniżenie γ z 72 do 50 mN/m daje +11 do +14%, a do 30 mN/m daje +27 do +35% (B9 i K1). To ten sam mechanizm, którego używają autorzy.

**Ważny warunek z naszego modelu dyfuzyjnego.** Przesunięcie na zewnątrz pojawi się tylko wtedy, gdy surfaktant zdąży osiąść na powierzchni przed skokiem:
- W ich geometrii SDS daje R_j/R_eq = 0,987–0,995, więc skok przesuwa się na zewnątrz prawie w pełni: +2% przy 0,5 mM, +26% przy 8 mM.
- Triton daje R_j/R_0 = 1,000–1,010, czyli **nie przesuwa** skoku, choć R_eq przewiduje do +35%.

Z tego, że skok u Stanleya i Du jednak się przesuwa, model wnioskuje, że ich płyn zachowuje się jak „szybki” surfaktant. Pasuje to do tego, że detergenty do naczyń są zwykle jonowe. To jednak **nasze przypuszczenie**, bo skład płynu nie jest podany.

**Czego model NIE wyjaśnia:**
1. **Spadku przy pierwszej dawce** (3,04 → 2,65 cm, −13%). Model równowagowy daje przy każdym surfaktancie tylko przesunięcie na zewnątrz. Do środka przesuwa skok w naszym modelu tylko Marangoni (etap 3b: −4 do −10% względem R_eq przy Da ≈ 1). Ten kierunek jest zgodny z danymi, ale autorzy sami uznają punkty dla wody za niepewne. Nie da się więc rozstrzygnąć, czy ten spadek jest prawdziwy.
2. **Pierścienia zmarszczek r_i** i nieruchomej powierzchni między r_i a r_j. Nasze modele liczą tylko film przed skokiem. Nie mają „czapy” surfaktantu zgromadzonego tuż przed skokiem, a to właśnie ją opisują autorzy.
3. **Wielkości efektu.** Wzrost o 13% wymagałby spadku γ_eq o ok. jedną trzecią w zakresie 0,7–4,4 mL/L. Bez pomiaru γ(c) tego płynu nie da się tego sprawdzić. Jeśli płyn był już przy 0,7 mL/L powyżej CMC, γ_eq prawie się nie zmienia i sam model równowagowy **nie** wyjaśniłby dalszego wzrostu. Wtedy musiałby działać inny mechanizm, np. słabnący Marangoni albo zmiana grubości filmu za pierścieniem (autorzy mierzą h o 50% większe od Watsona, rys. 5, s. 12).

## 4. Wniosek dla projektu

- Rys. 3 Stanleya i Du **nie przeczy** hipotezie: wzrost r_j z c to efekt równowagowy, który nasz model zawiera.
- Do **ilościowego** porównania brakuje γ(c) płynu i Q. Rys. 3 nadaje się tylko do porównania **jakościowego**.
- Pierścień r_i to osobna fizyka („czapa” Marangoniego przed skokiem). To kandydat na rozszerzenie modelu w etapie 4–5, a nie coś, co już umiemy.
- Następne porównania (Bush i Aristoff, Mohajer i Li) wymagają tych samych braków: znanego surfaktantu, stężenia i γ. Dlatego warto, żeby maile do autorów zostały wysłane.

## 5. Pytania kontrolne (do nauki później)

1. Dlaczego niższe γ przesuwa skok na zewnątrz w kryterium We = 1? Pokaż to wzorem.
2. Czemu w warunkach Stanleya i Du można pominąć grawitację? Jakie liczby to pokazują?
3. Dlaczego Triton w modelu nie przesuwa skoku, choć obniża γ_eq bardziej niż SDS?
4. Które dwa mechanizmy w naszym modelu działają w przeciwnych kierunkach i który wygrywa dla „szybkiego” surfaktantu?
5. Jakiego jednego pomiaru brakuje, żeby porównać model z rys. 3 ilościowo?
