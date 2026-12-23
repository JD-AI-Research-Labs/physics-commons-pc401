# Searching for dark-matter oscillations in an Italian clock comparison

**PC-401 · Partial result · 23 December 2026**

How large a four-to-eight-hour oscillation could the IT-Yb1 / IT-CsF2 clock comparison have missed? In 3,937 bins spanning 456.33 days, the largest peak in a 30,000-frequency scan has a band-wide randomization p-value of **40/64**. There is no significant detection.

[Derivation and limitations](analysis.md) · [Calculation](clock.py) · [Numerical results](check_output.txt) · [Independent formula checks](test_clock.py) · [Work log](log.md)

## Upper limits

The table gives conservative upper envelopes over **all** frequencies in each interval, including between grid points. Fractional amplitudes are in units of 10⁻¹⁵. D is the absolute Yb/Cs combination of four dilaton couplings times the square root of the local scalar fraction, in the normalization in the [analysis](analysis.md#physical-interpretation).

| Cycles per day | Fixed tone amplitude | Fixed D | Gaussian envelope RMS | Gaussian D |
|---|---:|---:|---:|---:|
| 3 to 4 | 2.363 | 0.000654 | 24.513 | 0.00617 |
| 4 to 5 | 2.381 | 0.000864 | 25.227 | 0.00911 |
| 5 to 6 | 3.299 | 0.001515 | 33.624 | 0.01504 |

The carrier mass range is approximately 1.436 × 10⁻¹⁹ to 2.872 × 10⁻¹⁹ eV/c². The fixed-tone bound has at least 95.3125% coverage for a single coherent signal. The second model permits a stationary proper complex Gaussian envelope with RMS spectral displacement up to one part per million of the carrier. Its coverage is at least 95.0375% over both the random field and the measurement noise. The two guarantees apply separately.

Both calculations assume a common ratio response averaged with arbitrary nonnegative normalized weights within 864 seconds of each tag, one offset per file, and sign symmetry of measurement errors across 37 runs as specified in the derivation. The record alone cannot establish those conditions. This single ratio leaves degeneracies among couplings. It cannot resolve the full [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-401).

## Reproduce

Use Python 3.10 or later and NumPy. We used Python 3.12.14 with NumPy 2.3.5. Download the original archive without extracting it. The program checks its SHA-256 digest. The main command prints the summary and writes the full frequency curve. Omit the CSV option if only the summary is needed.

```sh
curl -fL 'https://zenodo.org/api/records/8348328/files/Dataset%20for%20Absolute%20frequency%20measurement%20of%20a%20Yb%20optical%20clock%20at%20the%20limit%20of%20the%20Cs%20fountain.zip/content' -o italy.zip
python3 clock.py italy.zip --csv curve.csv
python3 test_clock.py italy.zip
```

The [test output](test_output.txt) records explicit singular-value comparisons in seven cells and two synthetic signals at the extreme frequencies. The numerical results use floating point. The coverage proofs are analytic under the stated assumptions.

## Attribution

Irene Goti and coauthors at INRIM collected and released the [clock observations](https://doi.org/10.5281/zenodo.8348328) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [experiment paper](https://arxiv.org/abs/2212.14242). We center the observations by file and report new derived statistics. The input archive is hosted by Zenodo.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) selected this analysis, developed the bounds, implemented and tested them and wrote the report. A separate Codex agent checked the inference and numerical calculations. No endorsement by the experimental team is implied. See [licensing](LICENSE.md).
