# Measured thin-film data for the JAP revision case study (third-party; treat as untrusted input)

Two public datasets, downloaded on 2026-12-14 (16:36–16:37 UTC) into
`data/measured/<dataset>/` with original file names and bytes. Every file was checked
against the repository's checksum: MD5 for Figshare, SHA-256 for Mendeley. The repository
metadata returned by each site's public API is stored next to the files
(`figshare_metadata.json`, `mendeley_metadata.json`).

There is no ground truth here. The aim is to show whether the paper's findings (overlap,
backgrounds, instrument width, excitonic edges, exponent choice) appear on real data. The
inspection below (written before any fit) used integrality and noise checks only; the fits are
in `results/measured/` (`examples/measured_cases.py`, `examples/measured_report.py`).

## Redistribution and attribution

Both datasets are published under the Creative Commons Attribution 4.0 International license
(CC BY 4.0, https://creativecommons.org/licenses/by/4.0/), which allows redistribution with
attribution. The license field was read from each repository's metadata, stored here
(`figshare_metadata.json`: `license.name` = "CC BY 4.0"; `mendeley_metadata.json`: `data_licence.short_name` = "CC BY 4.0"). The files in
this folder are **unmodified copies** (byte-identical, see the checksums at the end), included
so the case studies can be reproduced. They are **not** covered by this repository's own
licenses (MIT for code, CC BY 4.0 for our generated results); the copyright stays with the
original authors. If you use them, cite the original datasets:

* Ahmed, Mohammed Elagib Ibrahim (2023). Effect of Er- and Yb doping on structure, optical and
  electrical properties ZnO thin films. University of Pretoria. Dataset.
  https://doi.org/10.25403/UPresearchdata.22120427.v1 (CC BY 4.0)
* Cañón-Bermúdez, J. D.; Mulcué-Nieto, L. F.; Restrepo-Parra, E. (2026). Raw XRD patterns,
  UV–Vis spectra and derived structural and optical parameters of InAlN thin films deposited
  by single-target reactive DC magnetron sputtering. Mendeley Data, V1.
  https://doi.org/10.17632/9p67d6bdjm.1 (CC BY 4.0)

Changes made by us: none to the files. Our derived results (fits, tables, figures) are in
`results/measured/` and `figures/measured/`.

---

## (a) University of Pretoria: Er/Yb-doped ZnO thin films (`up_zno_er_yb/`)

* **Title:** Effect of Er- and Yb doping on structure, optical and electrical properties
  ZnO thin films
* **DOI:** 10.25403/UPresearchdata.22120427.v1 (Figshare article 22120427), published
  2023-05-29
* **License:** **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/)
* **Citation as given by the repository:**
  > Ahmed, Mohammed Elagib Ibrahim (2023). Effect of Er- and Yb doping on structure, optical
  > and electrical properties ZnO thin films. University of Pretoria. Dataset.
  > https://doi.org/10.25403/UPresearchdata.22120427.v1
* **Related:** supplement to https://doi.org/10.1016/j.mssp.2019.05.029; thesis at
  https://repository.up.ac.za/handle/2263/89679. The tables and figures PDFs are thesis
  chapters.

| file | size (B) | format | content |
|---|---|---|---|
| `Ahmed_datasets_2023.xlsx` | 1,059,037 | Excel workbook, 30 sheets | XRD, UV-Vis, Tauc, Raman, PL, I-V, C-V, DLTS for all films |
| `Ahmed_Tables_2030.pdf` | 250,108 | PDF, 4 pages | thesis tables 2.1–4.13 (incl. published Scherrer sizes and gaps) |
| `Ahmed_Figures_2023.pdf` | 5,335,421 | PDF, 41 pages | thesis figures with captions (incl. SEM images) |
| `Ahmed_Research instruments_2030.pdf` | 147,494 | PDF, 1 page | list of instruments (names only) |

### Films and substrates (from the figure captions and tables)

The workbook holds **four different undoped ZnO films**, one per thesis chapter, all sol-gel
spin coated. The n-Si substrate appears only in the Schottky diodes for the electrical data.

| film | substrate, anneal | XRD sheet | UV-Vis sheet | published (002) FWHM, 2θ, D, Eg |
|---|---|---|---|---|
| Table 4.1 film | ITO/glass, 600 °C (Fig. 4.2, 4.4) | `XRD ZnO` | `UV-Vis ZnO`, `Tauc ZnO` | 0.181°, 34.477°, 48 nm, 3.23 eV |
| Table 4.4 film ("Undoped ZnO" of the Er/Yb series) | microscope slide, 600 °C (Fig. 4.11) | `XRD Er and Yb doped`, column ZnO | none | 0.196°, 34.514°, 42 nm, not given |
| Er0 film (Er series) | microscope slide, 500 °C (Fig. 4.24) | `XRD Er different`, column Er0 | `UV-Vis Er-doped at different`, Er0 | 0.254°, 34.469°, 32 nm, 3.024 eV |
| (Er,Yb)0 film (co-doped series) | microscope slide, 500 °C (Fig. 4.37) | `XRD (Er-Yb)co-doped`, column (Er,Yb)0 | `UV-Vis (Er-Yb)co-doped`, (Er,Yb)0 | 0.336°, 35.243°, 26 nm, 3.22 eV |

### XRD

| sheet / column | 2θ range, step | raw counts? | peaks present |
|---|---|---|---|
| `XRD Er and Yb doped` / ZnO (and Er, Yb) | 10.00–45.02°, 0.0508° (regular), 691 pts | **Yes.** Integer values; background variance/mean 1.07 (Er 1.05, Yb 1.16) | ZnO (100), (002), (101) only. A strong amorphous glass hump at about 15–35° lies under all three. |
| `XRD ZnO` | 8.62–82.62°, 0.0059–0.0069° (irregular), 11,250 pts | **No.** Non-integer; variance/mean 0.44–0.54 (smoothed or resampled; may be digitised) | ZnO (100), (002), (101), (102), (110), (103), (112), **plus the ITO substrate** In₂O₃ (222) 30.6°, (400) 35.5°, (431) 45.7°, (440) 51.0°, (622) 60.7°. ITO(400) sits 0.8° from ZnO(101), a real overlap. |
| `XRD Er different` / Er0 (Er2–Er6) | 10.00–75.02°, 0.0508°, 1,281 pts | **No.** Non-integer; variance/mean about 0.02 (heavily smoothed); the doped columns are background-subtracted (negative values) | ZnO (100), (002), (101), (110), (103), (112) |
| `XRD (Er-Yb)co-doped` / (Er,Yb)0 | 15.00–79.97°, 0.1015°, 641 pts | **No.** Non-integer; variance/mean about 0.06 | ZnO reflections all shifted by about +0.8° (the published (002) is at 35.243°, against 34.406° in JCPDS 76-0704): a 2θ zero/displacement error |

* **Wavelength, monochromator, diffractometer:** **not stated anywhere** in the dataset (the
  instrument PDF only says "X-ray diffraction (XRD)"). Peak positions agree with the Cu Kα
  cards. Whether Kα2 is present cannot be decided at a 0.0508° step, because the (002) Kα1–Kα2
  splitting is about 0.09°.
* **Instrument standard (LaB6/Si):** none.
* **Microscopy:** SEM images with cross-sections exist only as pictures in the figures PDF
  (Fig. 4.1, 4.11, 4.23, 4.36). No numeric grain size or thickness is given.

### UV-Vis

| sheet | quantity | range, step | notes |
|---|---|---|---|
| `UV-Vis ZnO` (Table 4.1 film, ITO/glass) | absorbance | 200–800 nm, 1 nm | `Tauc ZnO` holds the authors' (αhν)² on 1.55–6.20 eV, exactly proportional to (A·hν)². |
| `UV-Vis Er-doped at different` | absorbance and %T (Er0–Er6) | 200–800 nm, 1 nm | A = −log₁₀T to a median of 0.003. Authors' Tauc columns included. |
| `UV-Vis (Er-Yb)co-doped` | absorbance and %T | 309–800 nm, about 1 nm | |

* **Film thickness: not given.** The authors' Tauc column implies a single constant
  thickness: 4.6 nm if their α is in cm⁻¹ (physically impossible), or 460 nm if it is in m⁻¹.
  The thickness is therefore not recoverable with confidence.
* **Substrate reference:** not stated. A = −log₁₀T, so there is no reflectance correction.
  For the ITO/glass film, ITO absorption below about 350 nm adds to the ZnO edge.
* **Artifact:** a step in absorbance between **348 and 349 nm (3.56 eV)** in both the ZnO and
  the Er0 spectra (|ΔA| = 0.09–0.16, against 0.007 for neighbouring points). This is probably
  a lamp or detector changeover, and it lies inside the ZnO edge region.
* **Excitonic shoulder:** the Table 4.1 film shows a plateau in (A·E)² at about 3.35–3.55 eV
  (`figures/measured/up_undoped_zno_xrd_tauc.png`). It ends at the 3.56 eV step, so part of it
  may be the artifact.

---

## (b) Mendeley Data: InAlN thin films (`mendeley_inaln/`)

* **Title:** Raw XRD patterns, UV–Vis spectra and derived structural and optical parameters
  of InAlN thin films deposited by single-target reactive DC magnetron sputtering
* **DOI:** 10.17632/9p67d6bdjm.1 (version 1), published 2026-12-09
* **License:** **CC BY 4.0** (Creative Commons Attribution 4.0 International)
* **Citation** (Mendeley's standard dataset citation; the supporting article is "submitted
  to Vacuum (Elsevier)" and not yet published):
  > Cañón-Bermúdez, Juan David; Mulcué-Nieto, Luis Fernando; Restrepo-Parra, Elisabeth
  > (2026), "Raw XRD patterns, UV–Vis spectra and derived structural and optical parameters
  > of InAlN thin films deposited by single-target reactive DC magnetron sputtering",
  > Mendeley Data, V1, doi: 10.17632/9p67d6bdjm.1
* **Institutions:** Universidad Autónoma de Manizales; Universidad Nacional de Colombia.

| files | format | content |
|---|---|---|
| 12 × `*.xy` (30–39 kB) | text, `#` header, "2theta_deg intensity_counts" | XRD of the 12 films |
| 12 × `*.xlsx` (about 111 kB) | Excel, one sheet, columns WL(nm), Abs, T% | UV-Vis of the 12 films |
| `InAlN_parameters.csv` | CSV | deposition conditions, **thickness**, published (002) position, FWHM, Scherrer D, microstrain, Vegard x, Tauc window, Eg, ΔE |

The description says the dataset contains "original Bruker .raw files". **No .raw file is in
the published file list** (25 files). The `.xy` headers say "Converted from <name>.raw
(Bruker RAW1.01)".

### XRD

* **Instrument (from the dataset's method text):** Bruker D8 Advance, Bragg–Brentano θ–2θ,
  "Cu Kα (1.5406 Å)", 40 kV / 40 mA, 1 s/step. 1.5406 Å is the Kα1 value; **no monochromator
  or Kα2 stripping is mentioned**.
* **Range and step:** 10–80° 2θ, step 0.02° (0.025° for M25 = `2_a_1.xy`).
* **Raw counts: yes.** All 12 files are integer-valued, with background (40–55°)
  variance/mean of 0.82–1.13.
* **Substrate:** soda-lime glass (strong amorphous hump at about 15–35°).
* **Peaks:** a single, very broad InAlN (002) reflection. The authors give 2θ = 32.16–32.82°,
  FWHM 0.062–0.104 rad (3.6–6.0°), D = 1.4–2.3 nm ("Scherrer, K = 0.9, without
  instrumental-broadening correction") and microstrain 0.054–0.089. Our quick peak search
  finds no other clear reflection (one weak feature near 62° in `3mT_40W`).
* **Instrument standard / microscopy:** none given.

### UV-Vis

* **Quantities:** absorbance and %T with A = −log₁₀T (exact), 190–1100 nm, step 0.2 nm,
  4,551 points per film.
* **Reference:** "uncoated soda-lime glass as reference" (dual beam), so the substrate is
  removed by the reference beam. No reflectance correction.
* **Thickness: given** for all 12 films (553–975 nm). Note the authors use α = A/d, not
  2.303·A/d.
* **Saturation:** A > 4 below about 297 nm (533 of 4,551 points in 9mT_20W). That region must
  be excluded.
* **Likely fringes:** films are 0.55–0.98 µm thick on glass, so interference fringes are
  likely in the transparent region (E2 situation). Not yet checked.
* **Published results:** Eg 1.90–2.97 eV with Urbach-like ΔE 0.14–0.30 eV, Tauc windows
  listed per film.

---

## Recommendation

| use | (a) Pretoria ZnO | (b) Mendeley InAlN |
|---|---|---|
| (i) Poisson-deviance whole-pattern WH | **Limited.** The only raw-count scan (Table 4.4 film) stops at 45°: three reflections (100), (002), (101) within 4.5° of each other, on a glass hump. Size and strain are barely separable over that range, so it is usable only as a constrained or size-only demonstration with a high-order background (study-4 S1 situation). The full-range ITO/glass pattern has the ideal reflections and a real ZnO/ITO overlap, but it is **not raw counts**, so the deviance does not apply to it (unit or estimated weights only, flagged as processed). | **No.** One broad reflection, so WH is not identifiable. |
| (ii) Single-peak Scherrer | **Yes, on the raw-count scan:** ZnO (002), (100), (101), compared with the published 0.196° / 42 nm (Table 4.4). Instrument correction is impossible without a standard, so results would be uncorrected, or use an assumed Caglioti function stated as such. | **Yes, as a stress case:** an extremely broad (002) on a glass hump with raw counts. It shows how much the background model drives D (study-4 S1), and that D ≈ 2 nm is near the amorphous limit. |
| (iii) Joint Tauc–Urbach with exciton and BIC | **Possible, with care.** The Table 4.1 film shows an excitonic-looking shoulder (E1 situation), but: no thickness (only the scale C is affected, not Eg or Eu); an ITO substrate absorbing in the same region; the 348–349 nm instrument step inside the edge, which must be masked or corrected; and no replicate spectra (noise must be estimated from the data). The Er0 film on plain glass avoids ITO but has the same step. | **Good for the joint fit and BIC exponent choice:** thickness given, substrate referenced, fine 0.2 nm step, 12 films with published Tauc windows to compare. Saturated points (A > 4) must be cut. Fringes (E2, no remedy implemented) and the absence of a resolved exciton are the main limitations. |

**Overall:**
* XRD: use the Pretoria raw-count ZnO scan for single-peak Scherrer and a constrained
  whole-pattern fit, and the InAlN patterns for the background/hump stress test.
* UV-Vis: use the InAlN spectra for the joint fit and BIC exponent choice, and the
  Pretoria ZnO spectra for the exciton case.

**Limitations common to both:**
* no ground truth
* no instrument standard, so instrumental broadening cannot be removed
* wavelength and monochromator not documented (Pretoria) or only partly documented (InAlN)
* processing history unknown for three of the four Pretoria XRD tables
* the InAlN `.raw` originals are missing (the `.xy` files are integer counts, so this does
  not block a Poisson analysis)

## Checksums (SHA-256)

```
24173e35fac4322df82e5a5893aed5c34657644c0d756bff6cdd56dc311bb3ab  up_zno_er_yb/Ahmed_datasets_2023.xlsx
946225515106aeb51572d57a27e9787f161c45d572d5bde4fe804c3fbca0d74f  up_zno_er_yb/Ahmed_Figures_2023.pdf
cb15329cad7814fb43fbb0b5c700763c859ae9cb481cf01fbe1613e7ad98981f  up_zno_er_yb/Ahmed_Research instruments_2030.pdf
a9368ae1ff6e281b228580bfff28114f31fe32b03627ec96f1da450f2a13eceb  up_zno_er_yb/Ahmed_Tables_2030.pdf
c66623418a1e3a57e2ee6e6818b27fe1de4b90e0dcfa3d8fb6cd956d5f08c1a8  mendeley_inaln/1 a 2.xlsx
f77b5716e2131858209a1e55d7a6c15c2078f8528784ef8e8201ed757aeb581e  mendeley_inaln/1_a_2.xy
b53278841439ed73c5917b3c9a306407c4c6488a5e5be3fe947452f194571d86  mendeley_inaln/2 a 1.xlsx
9dc68e365951c3147798b974b0096f8ae5743b3ad96c647b0ca4a6c2602f86c6  mendeley_inaln/2_a_1.xy
e3cbfcecb3f5d557caf4878d5c1e65988d92e74a2131fdcc9c043281ab0b64dc  mendeley_inaln/3 a 1.xlsx
78243e366a7d23fa3c6f4e98a43f4049ac4a7bcc5f7d59a8ab82742a26803628  mendeley_inaln/3_a_1.xy
d7999f286cfe21f377c795c8e726f8553704f8120ab42e5786e1a7159959a8b2  mendeley_inaln/3mT_ 20W.xlsx
415105b670b98415e22a25f63c58fb76df9770ea10d2692c0549aec88931eb5a  mendeley_inaln/3mT_20W.xy
dc75a1f2459dcd39d56f2661531270c4370ff0458de82ce6c57b65b7e89c5fc0  mendeley_inaln/3mT_40W.xlsx
9a1b6007ca330a7ff25576ba49e64015e62393c7221691da09d72ddec98d0831  mendeley_inaln/3mT_40W.xy
481798b1f735252abc341b190d484de9a69e286b0139fcb74890422e61b37896  mendeley_inaln/3mT_50W.xlsx
1bfcdb4ed8a39bb1c4d5b8d1ba6c7f59031073c49212b7dbdb43fcb1dd25ab65  mendeley_inaln/3mT_50W.xy
c3b75bf12101ff059f4a596f42336fd9d2c420b7a6a1fd05555dfbe13d80a36a  mendeley_inaln/9mT_20W.xlsx
b72bae435c05b16b14bafbe4a473a7d621151b808b191e4122ca1bb44b4e1e0e  mendeley_inaln/9mT_20W.xy
038ff88229797ac3570af4f3bfbcafc7ee81ff62f4591873baf11f70823bf693  mendeley_inaln/9mT_30W.xlsx
5ebe28d314a661400772339b5cefc3d8d980a3ad02f5b854719d019e46446e8e  mendeley_inaln/9mT_30W.xy
8073e1bde1d7e6033c23ca98c52ec26259c9872d9c8b26f101f6c619f198f2e5  mendeley_inaln/9mT_40W.xlsx
51838a79958bb37c10c2a8c82fd2b01375d38d097e6fe39526ff9a61602bc397  mendeley_inaln/9mT_40W.xy
b308ee9bca1ecfd263dd484a0cc9d079319ac0374cc1683278188959544de433  mendeley_inaln/InAlN_parameters.csv
6112bd13fe176575783d8af47ffa17834d726155c981a723c8a5ad574d3aebb6  mendeley_inaln/sccm 12.5.xlsx
caa42ccb3e2df126c87066439c38895f4b4c9cf5337455bddbc9993508861f0c  mendeley_inaln/sccm 17.5.xlsx
651b4165e8b399945a780d429b8ba3bc74fec6db8c6f71645fd07a5e36c51409  mendeley_inaln/sccm 22.5.xlsx
8ee1b5a0d804c75d2063ce92ed2fff5f482ce958a19b6e3027d79f1532395f33  mendeley_inaln/sccm_12.5.xy
883c6bf0d3205d05fd10965ee8a2de73bd0231cd3bfbcd5c2e273b866ad9ce05  mendeley_inaln/sccm_17.5.xy
dd384e5b1ebe69397bfbc73ad9820fb44a1217a486262eb6b4017a19cfe406c4  mendeley_inaln/sccm_22.5.xy
```

The figure `figures/measured/up_undoped_zno_xrd_tauc.png` was made by a plotting script kept
outside the repository (this step committed data, README and figures only).
