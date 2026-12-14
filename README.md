# Surfactant adsorption kinetics and the circular hydraulic jump

**Where does soapy water jump?** A numerical thin-film model of the circular hydraulic jump that includes surfactant transport, adsorption, Marangoni stress and bulk diffusion (Ward–Tordai).

Author: **Khac Minh Hoang**, independent researcher, Warsaw, Poland. ORCID [0009-0004-8109-5757](https://orcid.org/0009-0004-8109-5757).
Status: ongoing high-school research project (started December 2026). Results so far are **model predictions, not measurements**.

> The working language of the project is **Polish**: code comments, stage reports (`*.md` in `etap*/`), the research plan (`plan.md`) and the lab journal (`DZIENNIK.md`). This README and `docs/summary_EN.pdf` are in English.

## The question

A jet hitting a flat plate spreads as a thin, fast film. At some radius R_j it suddenly thickens: this is the circular hydraulic jump. For kitchen-sink flow rates, R_j is set mainly by surface tension γ (Bhagat et al. 2018, *J. Fluid Mech.* 851, R5): R_j ∝ (ρQ³/νγ)^(1/4).

A surfactant lowers γ, but only once its molecules reach the surface. The film travels from the jet to the jump in only ~14 ms. A tensiometer measures equilibrium γ; the jump "sees" the γ of a young surface.

**Hypothesis.** R_j is controlled by the ratio of the surfactant adsorption time to the film transit time, not by equilibrium γ alone.

## What the model shows so far

| Surfactant | Model result (Q = 1 L/min, 2 mm nozzle, below CMC) |
|---|---|
| SDS (fast) | Jump within 0.6% of the equilibrium-γ prediction |
| Triton X-100 (slow) | Jump within 1% of **clean water**, although equilibrium γ predicts up to 28–35% larger R_j at the CMC |

- The Triton result changes by < 1% when the diffusion coefficient varies tenfold.
- The limiting step is bulk diffusion, not interfacial attachment.
- Marangoni stress is ≤ 4% of wall shear for these cases.
- A predicted "non-monotonic" intermediate regime gives effects of only 1–4%, below the typical measurement scatter (~3%).

**Testable prediction:** at the same equilibrium γ (≈ 47 mN/m: SDS 4 mM vs Triton X-100 ≈ 0.02 mM), SDS should give a jump ≈ 12–16% larger than clean water and Triton X-100 none.

**Main limitations:**
- Instantaneous attachment kinetics (k_a unknown).
- The jump criterion (We = 1) is debated in the literature.
- Only concentrations below the CMC are modelled; T = 25 °C is assumed.
- The SDS equation of state is our own fit to digitised literature data.
- No direct quantitative comparison with surfactant experiments is possible yet, because the published data lack concentration and γ.

See `PODSUMOWANIE_PROJEKTU.md` (Polish) or `docs/summary_EN.pdf` for a one-page overview.

## Repository structure

| Folder | Content |
|---|---|
| `etap1/` | Basics: Langmuir adsorption, Watson (1964) similarity profile, film constants |
| `etap2/` | Base model without surfactant (`watson.py`) and validation against digitised data of Bhagat et al. (2018) and Mallik et al. (2026) |
| `etap3/` | Surfactant models: insoluble/kinetic (`surfaktant.py`), Marangoni BVP (`marangoni.py`), diffusion/Ward–Tordai main variant (`dyfuzja.py`), tests and results |
| `etap3/parametry/` | `parametry_surfaktantow.csv`: every literature parameter with author, year, link, page and verification status |
| `etap4/` | Comparison with experiments (so far: Stanley & Du 2012) |
| `*/wykresy/` | Figures and text outputs of every script |
| `*/dane/` | Digitised data and saved intermediate results |
| `plan.md`, `DZIENNIK.md` | Research plan and lab journal (Polish) |

Script names follow `e<stage>_<number>_<topic>.py`. Each stage has a report (`0x_*.md`) explaining the model, tests, results and limitations.

## How to run

Requires Python ≥ 3.10.

```bash
git clone https://github.com/hkminh2010-crypto/surfactant-hydraulic-jump.git
cd surfactant-hydraulic-jump
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Run each script **from its own folder** (they use relative paths):

```bash
cd etap2 && python e2_01_porownanie_bhagat2018.py     # base model vs. Bhagat et al. 2018
cd ../etap3 && python e3_09_testy_dyfuzja.py          # tests of the diffusion model
python e3_10_dyfuzja_wyniki.py                        # SDS and Triton X-100 results
cd ../etap4 && python e4_01_stanley_du_kierunek.py    # Stanley & Du conditions
```

Outputs go to the `wykresy/` folder of the stage. Most scripts finish in seconds. Parameter maps (`e3_02`, `e3_04`) take a few minutes. `etap3/watson.py` is a small loader for `etap2/watson.py`.

The digitisation scripts `etap2/e2_00_*.py` and `e2_03_*.py` need page images of the cited papers, which are **not** included (copyright). Their outputs (`etap2/dane/*.csv`) are included.

## Data provenance

- All literature numbers are listed with source and page in `etap3/parametry/parametry_surfaktantow.csv` and the stage reports. Statuses: `ZWERYFIKOWANE` = checked in the PDF; `WLASNE_DOPASOWANIE` = our own fit; `INNY_UKLAD` = other interface; `BRAK` = not found.
- Digitised data (`bhagat2018_fig3a.csv`, `mallik2026_fig13b.csv`, `sds_tajima_rys5a.csv`, `stanley_du_rys3_rj.csv`) were read from published figures. They are **not** the authors' raw data, and each file states its reading uncertainty.

## AI assistance

The code, analyses and reports were developed with the help of an AI assistant (Claude, Anthropic). The assistant acted as a supervisor and coding aid, and its output was reviewed by the author. Every literature value was checked against the source PDF, as recorded in `DZIENNIK.md`.

## License

Code: MIT (see `LICENSE`). Cite this work via its Zenodo record (DOI to be added).
