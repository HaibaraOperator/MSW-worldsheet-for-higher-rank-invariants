# X10 modular forms

[Repository overview](../../README.md#x10-modular-forms) · [Direct indices](X10.csv) · [Coverage](X10_coverage.csv) · [Ranks 11–50](X10-coverage.md) · [Calculation flags](../README.md#x10-flags)

[`modular_form_X10.csv`](modular_form_X10.csv) gives **five independent series at ranks 1–3**. Their expressions determine every grade under the MSW modular anomaly and the stated geometric assumptions. The two preview arrays use grades 0–16, with exponent `q_lead + j`. The direct coverage counts remain unchanged.

- [Rank 1](https://arxiv.org/pdf/2301.08066#page=35) uses the two primitive coefficients $3,-575$.
- Rank 2 uses the [Hurwitz class number formula](https://arxiv.org/pdf/2312.12629#page=17). Our fixed-stability incidence calculations supply the three polar terms absent from `X10.csv`, subject to local sign assumptions.
- The [rank-3 reconstruction](https://arxiv.org/pdf/2612.02600#page=17) uses four direct entries and seven more polar terms obtained by [wall crossing](https://doi.org/10.5281/zenodo.24757092) from the [X10 PT file](../GV%26PT/X10/PT_X10.json). The last neutral pole is 248,116,927,923 from `PT(21,-100)`. Subsequent coefficients require no additional curve data.

## Generating coefficients

[Download the 5,005 coefficients](X10_coefficients_j1000.csv) through **Fourier grade 1,000**. Each series has 1,001 rows including grade zero. The grade `j` counts powers above that sector’s prefactor. The curve degree `d` stays fixed. To reproduce the table from the repository root, run the [Python generator](modular_form_X10.py) with Python 3.10 or newer. It uses the standard library and the adjacent modular form CSV.

```sh
python data/X10/modular_form_X10.py --grade 1000 --output X10_coefficients_j1000.csv
```

Use `--max-rank 2` to omit the rank-3 reconstruction. The generator checks both preview arrays at the requested grades up to 16.

## Formula conventions

The row key `(r,d)` uses charge conjugation, so `(3,1)` covers both nonzero residues. `h` generates `bar_Omega` and `Omega_series` removes multicovers. `M(r,d)` is the weakly holomorphic part in that row. The columns `A` and `B` use $\Delta=\eta^{24}$ and `D_theta` is the Serre derivative. The mock terms use Hurwitz class numbers and the [rank-three Vafa–Witten series](https://arxiv.org/pdf/1709.10098#page=45). The weight is $-3/2$ and the mock depth is $r-1$.

## Boundary conditions at ranks 4–6

Even with lower ranks fixed, the [modular constraints](https://arxiv.org/pdf/2204.02207#page=28) leave the following freedom. Grade ranges list all missing direct polar entries, including those related by a constraint.

| Rank | Polar entries | Direct entries | Modular constraints | Direct inputs still needed | Missing direct grades by degree | [Geometry](fixed/fixedgeo_poles.csv) | [With GV](fixed/fixedgv_poles.csv) | [Free with GV](fixed/RESULTS.md) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 4 | 26 | 10 | 1 | 15 | `d=0` 4–8, `d=1` 3–8, `d=2` 3–7 | 26 | 26 | [0](fixed/CLOSURE.md) |
| 5 | 37 | 13 | 0 | 24 | `d=0` 5–12, `d=1,2` 4–11 | 31 | 33 | [4](fixed/NEXT.md) |
| 6 | 71 | 21 | 1 | 49 | `d=0` 6–17, `d=1,2` 5–17, `d=3` 5–16 | 39 | 41 | 29 |

At ranks 4 and 6 the single constraint can fix the last neutral pole once the other missing poles and the lower ranks are known. For example, at rank 4 the allowed addition $E_4^{11}E_6\,\eta^{-104}\sum_{k\in\mathbb Z}q^{(4k+\mu)^2/8}$ preserves the ten direct entries and changes the neutral coefficient at grade 4.
