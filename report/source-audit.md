# Figure 5 source audit

Primary version examined on 2026-12-10 was [arXiv:2612.10706v1](https://arxiv.org/abs/2612.10706v1), dated 7 December 2026. We read the PDF and inspected the submitted TeX and original `aaafig.png`. The arXiv source lists a TeX main file, a style file and figures. It contains no MATLAB experiment file or boundary data. The public abstract lists no linked experimental supplement. The paper cites a precursor with related plots. Its §12 reports a second-pass AAA procedure for different experiments, including `log(-z)` on a nonconvex region, rather than specifying Figure 5’s data.

| Item | Paper or source | Independent setting |
|---|---|---|
| Square exponential | Section 5, `[-2,2] × [-2,2]` | Straight sides and uniform arclength, CCW starting at `2-2i` |
| Square root | Section 5, principal target `sqrt(3.5+3.5i-z)`, radius 3 in text | Radius 3 control and radius 4 artwork case, parameter starts at positive real axis |
| Radius measurement | Raster top-middle box x≈874–1434, disk x≈1042–1266, a width ratio of 0.4 | Radius 4 follows from plot width 20. Pixel uncertainty is much smaller than the radius difference |
| Logarithm | Section 5, `log(5-z)` on an unnamed nonconvex region | Principal branch and a Fourier reconstruction of a digitized radial boundary |
| Number and order of samples | Unspecified for Figure 5 | 2048 endpoint-free uniform parameter samples, fixed order |
| Degree and stopping | Target degree 6. Exact tolerance, initial phase and stopping arguments unspecified | Degree cap 6, tolerance zero |
| Cleanup | Chebfun AAA named, exact Figure 5 settings unspecified | Report doublets and retain the fits. No doublets flagged in the four reconstructions |
| Green dots | Appendix, zeros of a second rational fit to the error | Analytic residual Newton and argument principle, plus independent precision checks |
| Lower row displayed errors | `4.9e-8, 3.7e-7, 1.4e-7` | Compare against independently sampled maximum errors |
| Upper row | AAA–Lawson in Appendix | Used as published context for plain AAA |

The Chebfun `aaa.m` documentation examined on the execution date specifies default relative tolerance `1e-13`, default cleanup, and Lawson defaults which depend on whether the degree cap is expressed as `degree` or `mmax`. No exact version or options for the paper’s runs are provided. Sources: [Chebfun aaa.m](https://github.com/chebfun/chebfun/blob/master/aaa.m), [Applications of AAA rational approximation](https://arxiv.org/abs/2510.16237).

## Source hashes and digitization

```text
807f96e0cac867aed08e836586a9e98b4a76be4fa6a82e95828e417149e4200c  PDF
7ddfce127d7529fb171f78f209d173f8e12fabc1d83c6600e8150e8bbf06c019  source archive
99f91b95d3fdedb92c36c51768267d05af4aa1d014206b38468206bb44c75ab6  aaafig.png
441e9acc2de48a2f15caeeb275442890ec1e43ce3934bcc84688952f1fcf7537  related applications PDF
```

```sh
curl -fsSL https://arxiv.org/src/2612.10706v1 -o /tmp/factor2-source.tar.gz
tar -xOf /tmp/factor2-source.tar.gz aaafig.png > /tmp/factor2-aaafig.png
convert /tmp/factor2-aaafig.png -alpha off -depth 8 RGB:- |
    node scripts/digitize.mjs > results/nonconvex_radius_coefficients.txt
```

The upper-right panel is calibrated against x≈1551–2111 and y≈141–699 (image coordinates). The curve is scanned along rays from the plot origin. The scan threshold is RGB channels below 70, with a shortened search bound within ±0.4 radians of the positive real axis to exclude a plotted pole. Ray pairs are averaged across the real axis and the first 25 cosine coefficients are retained. Resulting digitization error and point ordering cannot be ruled out as causes of differences from the original error labels.
