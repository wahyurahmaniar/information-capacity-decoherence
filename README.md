# Information Capacity Decoherence

![Graphical abstract](graphical_abstract.png)

Code that reproduces the numerical results and figures of

> W. Rahmaniar and B. Ramzan,
> Information capacity decoherence: A temporal-memory bound on quantum coherence,
> Annals of Physics 497, 170864 (2027).
> https://doi.org/10.1016/j.aop.2026.170864

## Purpose

The paper proposes information capacity decoherence (ICD), a framework in which
the time a bounded system can keep quantum coherence is limited by its finite
capacity to store temporal information. Past memory, present structure and
future branching share one information budget, which the Bekenstein limit
bounds and which the system spends at the Margolus–Levitin rate. The result is
a capacity-limited coherence time
$`\tau_{\mathrm{cap}} \le (\pi^2/\ln 2)\,R/(c\chi)`$, where the complexity
factor $`\chi`$ grows with the history entropy that the system produces in each
orthogonalization interval. Within the paper's assumptions the bound depends on
internal organization as well as on mass: two systems of equal mass, size and
isolation receive different coherence-time bounds when their branching
complexity differs.

This repository computes that branching rate for six-site spin chains, from the
Hamiltonian, the initial state and the coarse-graining family, by exact
diagonalization and decoherent histories. It reproduces Tables 7 and 8,
Figures 1 to 5, the diagnostics of Appendix B, and the history-space evaluation
of the dephasing generator in Section 6.4, and its scripts depend only on
NumPy, SciPy and Matplotlib.

No quantity is tuned to reproduce an observation. There is one least-squares
fit in the code, in `icd_toy_model.py`, which extracts the OTOC growth rate
`lambda_L` from the computed correlator. The published experimental systems that
appear in Figure 3 are plotted as context markers at their own preparation
conditions and are not fitted to the curves.

## Install and run

```bash
git clone https://github.com/wahyurahmaniar/Information-capacity-decoherence.git
cd Information-capacity-decoherence
pip install -r requirements.txt

python history_check.py > history_check.json   # Table 8, and inputs to Figures 2(b) and 4
python fig2_data.py                            # per-step coherence numbers for Figure 2(b)
python lindblad_history_check.py               # history-space image of the generator, Section 6.4
python icd_toy_model.py                        # Table 7, the OTOC proxy diagnostics
python numcheck_r2.py                          # 20 checks of the analytic statements

python otoc_diagnostics.py                     # Appendix B, diagnostics of the OTOC rates
python make_tables_b.py                        # rows of Tables B.1 to B.3

python make_figure1.py   # new_fig1.eps/.png   capacity constraint and its completion (schematic)
python make_figure2.py   # new_fig2.eps/.png   decay law, and unconstrained coherence-number growth
python make_figure3.py   # new_fig3.eps/.png   four decoherence timescales against mass
python make_figure4.py   # new_fig4.eps/.png   history quantities against the OTOC proxy index
python make_figure5.py   # new_fig5.eps/.png   branching rate and complexity factor against disorder
python make_figure_b.py  # new_fig6, new_fig7  Figures B.1 and B.2 of Appendix B
```

Figure files are not kept in the repository. Each figure script writes its
figure to the working directory as `.eps` and `.png`.

`history_check.py` and `fig2_data.py` each take a few minutes, since they
propagate branch vectors for eight and seven coarse-grainings over twelve
disorder realizations. Their results are committed as `history_check.json` and
`fig2_data.json`, so the figure scripts can be run on their own.

## What each file does

| File | Purpose |
|---|---|
| `history_check.py` | Branch vectors of the left-half magnetization family at intervals `tau_ML`; per-step support count `N_hist`, history entropy `H_n`, per-step increment, Renyi-1/2 entropy, coherence number. Produces Table 8 and the ceilings of Figure 4(a). |
| `fig2_data.py` | Coherence number and effective branch number per coarse-graining step, for the ordered chain and the random-field chain at `W/J = 4`. Disorder averages are taken on `log2`, so the quoted growth rate is the mean per-realization rate. |
| `lindblad_history_check.py` | Applies the dephasing generator of Eq. (40) to the ordered chain and compares the resulting history-space decoherence functional with the unitary one, giving the suppression factors quoted in Section 6.4. |
| `icd_toy_model.py` | Out-of-time-order correlator, Loschmidt echo and dynamical energy scale for the four Hamiltonians; the proxy branching factor `log2 b = lambda_L tau_ML / ln 2`, the complexity factor and `tau_cap`. Produces Table 7 and writes `toy_model_results.json`. |
| `otoc_diagnostics.py` | The diagnostics of Appendix B: raw `C(t)` curves, fitting windows, slopes with their standard errors, comparison with a power-law description by `R^2` and AIC, sensitivity to the choice of probe operators, and the `C(0) = 0` point. Writes `otoc_diagnostics.json`. |
| `make_tables_b.py` | Body rows of Tables B.1 to B.3, from `otoc_diagnostics.json`. |
| `numcheck_r2.py` | Independent re-derivation of every quantitative statement in the paper: the chain-rule ceiling of Lemma 2 on random families, Proposition 1's bracket, Proposition 2's purity bound on random states, the pairwise visibilities, the calibration constants, and the arithmetic of Tables 7 and 8. Prints `ALL PASS`. |
| `make_figure1.py` … `make_figure5.py`, `make_figure_b.py` | Figures 1 to 5 and Figures B.1 and B.2, each written as `.eps` and `.png`. Figure text is Times New Roman where available, falling back to a metric-compatible serif. |
| `make_graphical_abstract.py` | The graphical abstract shown above. |

## Model

Six sites, open boundaries, `J = 1`, initial state the domain wall
`|up up up down down down>`. Four Hamiltonians:

- ordered XX chain,
- XX chain with random longitudinal fields, `h_i ~ U[-W, W]`,
- XX chain with random couplings,
- Heisenberg chain with random fields.

The dynamical energy is the energy uncertainty in the initial state, and the
sampling interval is `tau_ML = pi hbar / (2 E_dyn)`.

In `icd_toy_model.py`, `lambda_L` is the slope of `log C(t)` over the window in
which the OTOC lies between `1e-8` and `0.1`, that is, above numerical noise and
below saturation; Appendix B reports how that choice behaves. `otoc` evaluates the definition directly with a matrix
exponential and `otoc_series` evaluates it from the spectral decomposition; the
two agree to machine precision, and the script asserts this on startup.

## Reproducibility

Disorder averages run over twelve realizations, seeds 0 to 11, so every number
in the paper is reproducible exactly. Standard deviations are plain `numpy.std`
(`ddof = 0`) throughout.

The two determinations use different random generators:

- `history_check.py`, `fig2_data.py` and `lindblad_history_check.py` use
  `numpy.random.default_rng(seed)`.
- `icd_toy_model.py` uses the legacy `numpy.random.seed(seed)`.

The random-field and Heisenberg variants hold `E_dyn` at the ordered value for
every realization, so the generator makes no difference to them. The
random-coupling variant draws its couplings from the stream, so its mean
`E_dyn` differs by a few per cent between Table 7 and Table 8. The paper refers
to these as independent random streams.

## Consistency checks

`make_figure5.py` plots the published values of Tables 7 and 8 as written in the
paper. Before drawing, it compares each of them against `toy_model_results.json`
and `history_check.json` and reports the outcome:

```
  Table 7 (rf): checked against toy_model_results.json, OK
  Table 8 (rf): checked against history_check.json, OK
```

Any entry that differs from the computed value by more than the printed
precision stops the script and is listed. Running `icd_toy_model.py` and
`history_check.py` first enables both checks; if a results file is absent the
script says so and draws the figure anyway. The script additionally verifies
that every complexity factor reproduces `(E_dyn / E_cap) * h_hist * tau_ML`.

`numcheck_r2.py` is the independent check of the analytic statements and of the
table arithmetic, and prints `ALL PASS`.

## How to cite

If you use this code, please cite the paper:

> W. Rahmaniar and B. Ramzan, Information capacity decoherence: A
> temporal-memory bound on quantum coherence, Annals of Physics 497, 170864
> (2027). https://doi.org/10.1016/j.aop.2026.170864

```bibtex
@article{rahmaniar2027information,
  author  = {Rahmaniar, Wahyu and Ramzan, Bilal},
  title   = {Information capacity decoherence: {A} temporal-memory bound on quantum coherence},
  journal = {Annals of Physics},
  volume  = {497},
  pages   = {170864},
  year    = {2027},
  doi     = {10.1016/j.aop.2026.170864}
}
```

## License

MIT. See `LICENSE`.
