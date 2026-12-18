# RRUFF powder XRD data (third-party; treat as untrusted input)

Used only by Study 8 (semi-real overlap). The files are read as numbers; nothing in
them is executed or followed.

| | zincite | galena |
|---|---|---|
| RRUFF ID | R050419 (sample R050419-1) | R070325 (sample R070325-1) |
| ideal chemistry | ZnO (measured (Zn0.99Mn0.01)O) | PbS (measured Pb1.00S1.00) |
| locality | Sterling Hill, Sussex County, New Jersey, USA | Cumberland, England |
| raw profile | `Zincite__R050419-1__Powder__Xray_Data_XY_RAW__68feb2b6155e974cec940e73a466.txt` | `Galena__R070325-1__Powder__Xray_Data_XY_RAW__4bed56368d74d6d0ac92d53e846c.txt` |
| metadata (DIF) | `Zincite__R050419-1__Powder__DIF_File__0a073e0b11a8ab50f9941e68389c.txt` | `Galena__R070325-1__Powder__DIF_File__90a34073a0bc327a93b98f953599.txt` |
| sample URL in the file header | https://www.rruff.net/odr/rruff_sample/R050419 | https://www.rruff.net/odr/rruff_sample/R070325 |

**Source.** The site no longer serves per-sample powder pages (the header URLs above return
404 as of the download date). Powder data are distributed as bulk archives:
* https://www.rruff.net/zipped_data_files/powder/XY_RAW.zip (91,779,732 bytes, last modified 2026-06-23)
* https://www.rruff.net/zipped_data_files/powder/DIF.zip (7,986,964 bytes)

Only the four members listed above were downloaded, by HTTP range requests
(`examples/rruff_fetch.py`). zipfile checked the CRC of each member. The processed
files (`XY_Processed.zip`) were **not** used; the RAW profiles were preferred.

**Download date:** 2026-10-08 16:19 UTC.

**File type:** "RAW Powder Diffraction Profile" (header `##FILETYPE`); two columns
"2θ (deg), counts", comma-separated, with `##` header and `##END=` lines.

**Wavelength:** 1.541838 Å (from the DIF files, `X-RAY WAVELENGTH`), i.e. the Cu Kα
weighted mean. The profiles contain the unresolved Kα1/Kα2 doublet.

**Step size:** 0.01° 2θ, 5.00–90.00° (8,501 points per file, regular grid).

**Raw-count check (passed):** all values are integers ≥ 3 (no zeros, no negatives).
In peak-free regions the variance of first differences / 2 equals the mean within
0.92–1.06, as for Poisson counts. Galena maximum 963 counts, zincite maximum 2,319 counts.

**SHA-256:** in `SHA256SUMS` (one line per file, `sha256sum -c` format).

**Terms of use.** No terms-of-use page was found on rruff.net on the download date
(`/terms-of-use/` and `/about/terms-of-use/` return 404). The "About" page
(https://www.rruff.net/about/) asks users to cite the RRUFF Project and external
contributors where applicable, and gives this citation:

> Lafuente, B., Downs, R. T., Yang, H., & Stone, N. (2015). The power of databases: the
> RRUFF project. Highlights in Mineralogical Crystallography, T Armbruster and
> R M Danisi, Eds., Berlin, Germany, W. De Gruyter, 1–30.

The DIF files also cite Downs et al. (1993), American Mineralogist 78, 1104–1107 (XPOW).
Sample sources named in the headers: Marcus Origlieri (zincite), James Shigley (galena).

**Not redistributed.** Because no redistribution terms could be confirmed (rruff.net returned
HTTP 403 to automated requests on 2026-12-18 and the 2026-10-08 check found no terms page), the
four RRUFF files are **not included in the public repository**; only this description, the
checksums and the fetch script are. Get them with

```
python examples/rruff_fetch.py study8
```

which downloads the four members into this folder (about 190 kB of a 100 MB archive pair)
and checks each against `SHA256SUMS`. If RRUFF has updated an archive member, the check
fails and Study 8 cannot be reproduced bit for bit. Everything else in the repository,
including the stored Study 8 results, works without these files.
