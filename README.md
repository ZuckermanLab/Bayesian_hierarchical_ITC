# Bayesian hierarchical ITC analysis

Bayesian inference of binding thermodynamics (ΔG, ΔH) from isothermal titration calorimetry (ITC) data, for arbitrary binding schemes and with a hierarchical model for uncertain concentrations.

Several isotherms are fit together. They share one set of thermodynamic parameters. Each isotherm gets its own concentrations, heat-of-dilution offset and noise level. The code does not fix concentrations at their nominal values. It treats them as unknowns whose prior width is itself a parameter learned from the data. Concentration error is often the biggest source of bias in ITC. With this model it shows up in the posterior instead of hiding inside ΔG and ΔH.

Sampling uses [pocoMC](https://github.com/minaskar/pocomc) (preconditioned Monte Carlo). It returns posterior samples and the Bayesian evidence (log Z), so you can compare binding models.

The method and its validation on synthetic and experimental data are described in [Otten et al., *Biophys. J.* (2026)](https://doi.org/10.1016/j.bpj.2026.03.031). Please cite this paper if you use the software (see [Citation](#citation)).

## Features

- **General binding schemes.** You define them in YAML: any number of components, binding states, stoichiometries and micro/macro degeneracies. Examples are included for 1:1, 1:2 (two sites on a dimer) and heterogeneous binding (two different ligands competing for a dimer).
- **Cooperativity.** Priors and posteriors can be placed directly on linear combinations of state free energies and enthalpies, such as ΔΔG = ΔG₂ − 2ΔG₁.
- **Hierarchical concentration priors.** Choose lognormal, Gaussian or uniform priors around the nominal concentrations. Their width can be one hyperparameter shared by all components, one per component, or several per component.
- **Reactions in the syringe.** If the syringe holds species that bind each other, the heat from dissociation on dilution is modeled.
- **Shared syringe loads.** Isotherms run from the same syringe load can share one syringe-concentration parameter.
- **Sequential analysis.** The posterior of a previous run (thermodynamics and/or concentrations) can serve as the prior for a new one.
- **Resumable runs.** Sampler state is checkpointed, so an interrupted run can continue.

## Repository contents

| File | Purpose |
|---|---|
| `exec_itc.py` | Entry point. Reads a config file, builds the model, runs the sampler and makes all plots. |
| `itc_classes.py` | Model code: binding structure and equilibrium solver, isotherm I/O and heat model, priors, likelihood, sampler wrappers and plotting. |
| `config_bayesian_ITC_one_to_one.yaml` | Example config: 1:1 binding (A + B ⇌ AB). |
| `config_bayesian_ITC_one_to_two.yaml` | Example config: ligand binding to the two sites of a dimer. |
| `config_bayesian_ITC_heterogeneous.yaml` | Example config: two ligands binding a dimer, including the mixed complex. |
| `create_synthetic_isotherms.ipynb` | Generates synthetic isotherms with known ground truth for testing. |
| `isotherms/` | Synthetic example isotherms (`syn_4_*` for 1:1, `syn_*_dimsyr_*` for 1:2). |

## Installation

```bash
git clone https://github.com/ZuckermanLab/Bayesian_hierarchical_ITC.git
cd Bayesian_hierarchical_ITC
pip install numpy scipy matplotlib pyyaml corner "pocomc>=1.0" torch emcee h5py pymc
```

`itc_classes.py` imports all of these at module level. `emcee` and `pymc` are needed even though the default pipeline samples with pocoMC.

## Quick start

Fit the bundled 1:1 example (three synthetic isotherms):

```bash
CONFIG_FILE=config_bayesian_ITC_one_to_one.yaml python exec_itc.py
```

The config file is passed through the `CONFIG_FILE` environment variable, not as a command-line argument. Results are written to `./<run_name>/`.

For a real analysis, at least three isotherms with different concentration ratios are recommended. The hierarchical concentration model needs more than one isotherm to separate concentration error from thermodynamics.

## Isotherm file format

Each isotherm is a CSV file. A header block of `key,value,...` lines comes first, followed by one line per injection:

```
components,monomer,dimer
concentration_estimate,3.90e-05,1.69e-04
in_syringe,False,True
T,25.0
filter_prior,2,1
skipped_inj,1
-8.84,2.0
-43.32,10.0
-42.69,10.0
...
```

| Key | Meaning |
|---|---|
| `components` | Component names, which must match `names_components` in the config. A component can be listed twice if it is in both cell and syringe. |
| `concentration_estimate` | Nominal total concentration of each component, in **M**: in the cell for cell components, in the syringe for syringe components. |
| `in_syringe` | `True`/`False` for each component. |
| `T` | Temperature in **°C**. |
| `V0` *(optional)* | Cell volume in **L** (default `1.42e-3`). |
| `skipped_inj` *(optional)* | 1-based indices of injections left out of the likelihood, e.g. the first small injection. |
| `filter_prior` *(optional)* | Expected syringe:cell stoichiometry, used when `filtering: True` (see below). |
| `truths` *(optional)* | Ground-truth parameters for synthetic data, used only for plotting. |
| data rows | `heat, injection_volume`: integrated heat per injection in **µcal**, injection volume in **µL**. |

ΔG and ΔH are in **kcal/mol**. Each state's ΔG is the overall free energy of forming it from free components, so for a 2:1 complex it includes both binding steps. The dissociation constant is K = exp(ΔG/RT).

## Configuration

Every config key is commented in the example YAML files. The main groups:

**Binding model**
- `binding_states`, `names_components`: names of the complexes and the species.
- `components_binding_states`: stoichiometry matrix, one row per state, one column per component. For example, `[[1,1],[2,1]]` means one monomer + one dimer for state 1, and two monomers + one dimer for state 2.
- `degeneracy_micro_macro`: statistical factor per state, e.g. `[2,1]` for two equivalent sites.
- `bounds`: prior bounds for ΔG of every state, then ΔH of every state.

**Cooperativity (ΔΔ quantities)**
- `dd_combinations`: coefficient vectors over the states. For example, `[-2,1]` gives ΔG_di − 2·ΔG_mono.
- `dd_names`: names for these combinations.
- `ddg_bounds`, `ddh_bounds`: bounds that constrain these combinations. One bound is broadcast to all combinations.

**Concentration priors (hierarchical part)**
- `prior_shape`: `lognormal` (recommended), `gaussian` or `uniform`, centred on `concentration_estimate`.
- `prior_width_bounds`: range of the uniform hyperprior on the relative width (`1` = 100%).
  - `[[0,2]]`: one width shared by all components.
  - `[[0,2],[0,2]]`: one width per component.
  - `[[[0,2],[0,2]],[0,2]]`: two widths for the first component.
  - `[]`: a non-hierarchical run with fixed widths.
- `order_isotherms`: when a component has several widths, says which width each isotherm uses, e.g. `[[0,1,1],[0,0,0]]`.
- `width`: fixed widths, used for non-hierarchical runs and initial prior plots. Must have the same structure as `prior_width_bounds`.
- `filtering`: if `True`, rejects prior samples whose syringe:cell concentration ratio is far from the `filter_prior` ratio in the isotherm file. This prevents unphysical stoichiometries.
- `same_syringe`: groups of isotherms that share a syringe load (see [Shared syringe loads](#shared-syringe-loads)).

**Nuisance parameters**
- `h0_auto`: sets the prior range of the per-isotherm heat offset (`dh0`) from the data.
- `jeffreys_sigma`: uses a 1/σ prior for the per-isotherm noise instead of a uniform prior.

**Sampler**
- `n_effective`: effective particle number for pocoMC. Increase it for complex models or many isotherms.
- `n_total`: total number of effectively independent samples to collect.
- `kernels`: number of parallel processes.
- `continue_run`: resumes from the latest checkpoint in `./<run_name>/`. The config is then reloaded from the copy saved in that folder.

**Using a previous posterior as prior**
- `posterior`, `posterior_path`, `posterior_indices`: KDE prior on the thermodynamic parameters from a previous run's samples.
- `posterior_concentration`, `posterior_concentration_path`, `posterior_concentration_indices`: the same, for concentrations.

### Shared syringe loads

If several isotherms used the same syringe load, list their 0-based indices (in the order of `isotherms`) as groups:

```yaml
same_syringe: [[0, 1], [2, 3, 4]]
```

All isotherms in a group then share one syringe-concentration parameter, taken from the first isotherm in the group. The others get no syringe-concentration parameter of their own. Leave it as `same_syringe: []` (the default in the example configs) if every isotherm has its own syringe load.

## Output

```
<run_name>/
├── config_*.yaml               copy of the config used
├── pmc_*.state                 pocoMC checkpoints (used by continue_run)
├── data/
│   ├── samples_reweighted.csv  equally weighted posterior samples (use these)
│   ├── samples.csv, weights.csv
│   ├── log_likelihood*.csv
│   ├── logz.csv                log evidence and its error
│   └── results_dict.npy        full pocoMC results
└── figures/
    ├── corner_prior.png, corner_full.png, corner_full_prior.png
    ├── corner_zoom.png         ΔG and ΔH only
    ├── corner_error.png        concentration-width hyperparameters
    ├── corner_conc_<i>.png     concentrations for isotherm i
    ├── corner_dd.png           ΔΔG / ΔΔH (if dd_combinations is set)
    ├── iso_<i>.png             data with posterior-predictive fits
    └── hist_*.png              1D marginals
```

Columns of the sample files are in this order:
1. `g<state>` for every state, then `h<state>` for every state.
2. For each isotherm: its concentrations (`iso<i>_<comp>_c` for cell, `iso<i>_<comp>_s` for syringe), then `iso<i>_dh0` and `iso<i>_sigma`.
3. The `prior_width*` hyperparameters.

## Synthetic data

`create_synthetic_isotherms.ipynb` builds isotherms from chosen ΔG and ΔH values, concentrations, injection schedule and noise level. It perturbs the nominal concentrations by a chosen relative error and saves a file in the format above, with `truths` included. Use it to check that a binding model and experimental design can recover known parameters before fitting real data.

## Tips

- More complex binding models or more isotherms need a larger `n_effective` to converge. If repeat runs disagree, increase it.
- Compare `logz.csv` across binding models fit to the same data to see which model the data support.
- Check `corner_error.png`. If a concentration-width hyperparameter piles up at its upper bound, the nominal concentrations disagree with the data more than the prior allows.
- Use `skipped_inj` to drop the first injection, as usual for ITC.

## Citation

If you use this software, please cite:

> L. Otten, D. R. Walker, E. J. Barbar, D. M. Zuckerman. Multiple data set Bayesian analysis synergistically boosts ITC parameter precision. *Biophysical Journal* **125**(18), 5299–5314 (2026). [doi:10.1016/j.bpj.2026.03.031](https://doi.org/10.1016/j.bpj.2026.03.031)

```bibtex
@article{otten2026multiple,
  author  = {Otten, Lisa and Walker, Douglas R. and Barbar, Elisar J. and Zuckerman, Daniel M.},
  title   = {Multiple data set Bayesian analysis synergistically boosts {ITC} parameter precision},
  journal = {Biophysical Journal},
  volume  = {125},
  number  = {18},
  pages   = {5299--5314},
  year    = {2026},
  doi     = {10.1016/j.bpj.2026.03.031},
  pmid    = {41852030}
}
```
