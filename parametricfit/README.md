# Parametric fit framework

H→μμ dimuon-mass fits: signal shapes from MC, a background envelope from the
data sidebands, and the Combine inputs built from them.

## Environments

| | fits (`sigFit.py`, `mcCoreFit.py`, `bkgFit.py`, `corePdfFit.py`) | everything else |
|---|---|---|
| where | conda (`pyenv`) | Combine container (v9.2.1) |
| why | needs ROOT ≥ 6.28 | needs the Combine libraries (ROOT 6.22) |

Enter the container from a clean shell. Otherwise conda's ROOT leaks in and
`RooDoubleCBFast` fails to load.
```bash
conda deactivate
singularity shell --cleanenv -B /work -B /ceph --nv /work/submit/jaeyserm/software/docker/combine-standalone_v9.2.1.sif
```
Run everything from `parametricfit/`.

## Layout

| where | what |
|---|---|
| top level | the chain: `sigFit.py`, `mcCoreFit.py`, `bkgFit.py`, `corePdfFit.py`, `buildWorkspace.py`, `biasStudy.py` (with `biasDiagnose.py` to see why a bias cell fails, `submitBias.py` to run it on Slurm); `optimizeBins.py` chooses the BDT bins; `dyCoreCompare.py` compares the FEWZ spline with the new FEWZ and DYTurbo DY shapes (alone, and against the DY MC per bin) |
| `fitlib/` | shared code: `config` (fit window, modes, lumi), `style` (CMS plot style), `signal` (the signal fit), `pdfDefinitions`, `dyCore`, `bwz`, `fewz` (with `fewz_spline.root`; `fewz_smooth.csv` and `dyturbo_smooth.csv` are the new FEWZ and DYTurbo predictions, read by `dyCoreCompare.py`), `agnostic`, `corePdf`, `mcCore`, `gof` (the χ² goodness of fit), `toyGof` (the same test on the bias study's toy fits), `bkgTable` (the table of background picks), `prepareFits`, `bdtBins` (the BDT cuts, `SELMVA`; `bdt_bins.json` from `optimizeBins.py --apply`), `bkgOrders` (each bin's selected background orders, `bkg_orders.json`, read by `buildWorkspace.py --members families`), and the steps `buildWorkspace.py` runs (`makeWorkspaces`, `bwsHrare`) |
| `studies/` | side studies of the signal shape, run as modules: `python -m studies.fitEtaBins 2024` |

## Workflow

Example: ggHcat, BDT bins, full Run 3. For one bin use e.g. `-b incl`.

**0. BDT bins** (conda, optional): the boundaries on `discrMVA` that
maximise the expected significance, as the Run 2 note chose its ggH
categories (AN-2019/124, Sec. 6.2).
```bash
python optimizeBins.py -c ggHcat -y Run3            # look
python optimizeBins.py -c ggHcat -y Run3 --apply    # use the recommended split
```
It prints the best boundaries for each number of bins (s, b, Z per bin,
in score and in signal efficiency) and the current cuts for comparison.
`--apply` writes the recommended split (`--nbins` for another) to
`fitlib/bdt_bins.json`, with how it was chosen and the cuts it replaces.
`fitlib/bdtBins.py` reads that file in place of its default `SELMVA` entry
for the category, so every fit uses it. Commit the file, then rerun
everything downstream with the new bins (`-b bdt0 ... bdt<n>`) in a new
`--wsdir`.

The fits record their cut (`provenance.selection`). `bkgFit.py` (for
`MCcore_*.json`), `corePdfFit.py` and `buildWorkspace.py` stop on an input
made with another cut than the one in force. Files from before this change
have no record and give a warning only.

**1. Fits** (conda)
```bash
python sigFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
for b in bdt0 bdt1 bdt2; do python bkgFit.py -c ggHcat -b $b -y Run3; done
```
By default `bkgFit.py` fits the six background families of the Run 2
analysis note's single-function bias study (Sec. 6.4.1, Fig. 6.20;
`DEFAULT_FAMILIES` in `fitlib/pdfDefinitions.py`): BWZRedux, BWZGamma,
FEWZ × Bernstein, S-exponential, S-power-law and Landau × Bernstein, every
parameter on data. `--all-run2` adds the rest of the note's Sec. 5.3
(`RUN2_FAMILIES`: BWZ × Bernstein, Bernstein, exp / power law + constant).
`--extra-models` adds the families beyond the note
(`EXTRA_FAMILIES`): `dyexp`/`dypow`, and `mcexp`/`mcpow`/`mcdy` once
`mcCoreFit.py` has run:
```bash
python mcCoreFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
for b in bdt0 bdt1 bdt2; do python bkgFit.py -c ggHcat -b $b -y Run3 --extra-models; done
```
Both write `WS_<year>/Bkg_<tag>_params.json`; to keep the two side by side,
give one of them its own `--wsdir` (and the signal there: `sigFit.py
--wsdir`), and `biasStudy.py` its own `--carddir` and `--outdir`, since it
skips toy jobs whose output already exists. Look for `CHECK THIS FIT` /
`<-- check` in the output.
Each `bkgFit.py` run also redraws the note's Table 6.13 over every BDT bin
fitted so far in its `--wsdir` (shape degrees of freedom and χ²/ndf per
family; `bkg_fits/<cat>/bkg_table_<cat>_<year>.png`), complete after the
last bin.

**2. Cards and workspace** (container)
```bash
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
```
Runs `fitlib/makeWorkspaces.py`, `fitlib/bwsHrare.py`, `combineCards.py` and
`text2workspace.py`, prints the yield table, and prints the commands below.
`--dry-run` only prints the commands.

**3. Limit and significance** (container). Always use `-t -1`: the workspace
holds the unblinded data.
```bash
OPTS="--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams \
  --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints \
  --X-rtd MINIMIZER_multiMin_maskChannels=2"
combine -M AsymptoticLimits -m 125 -t -1 --run expected --rMin 0 -d WS_Run3/ggHcat_bdt_Run3.root -n _ggHcat_bdt_Run3 $OPTS
combine -M Significance -m 125 -t -1 --expectSignal 1 -d WS_Run3/ggHcat_bdt_Run3.root -n _ggHcat_bdt_Run3_sig $OPTS
```

**4. Bias study** (container, hours: use tmux)
```bash
python -u biasStudy.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 1000 -j 10
python biasStudy.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --only report   # replot only; conda is fine
```
The Run 2 note's single-function study (Sec. 6.4.1) instead: every family's
F-test pick as a truth, each fitted with one function at a time.
```bash
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members families
python -u biasStudy.py --mode single -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 2000 -j 10
```
On Slurm (from the submit node, any environment), one job per test (bin ×
truth × fit function, all `--ntoys` toys): a `prepare` job per bin
(`biasStudy.py --only prepare`: workspace, r range, significances, all the
toys), then an array of `--only fit --truth I --fit J` tasks, then the
report. Scripts, task list and logs in `<outdir>/slurm/`; `--dry-run`
writes them without submitting, and resubmitting redoes only what is
missing:
```bash
python submitBias.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 1000 --outdir BIAS
```
When a bin needs other orders than its F-test picks, test them in a copy
of the cards (`--order` sets a family's order in every bin of `-b`), then
record the run that settles the bin in `fitlib/bkg_orders.json` (tracked:
commit it with the decision). `--members families` builds each bin with
its entry's orders from then on, a family it does not list at its F-test
pick; `--order` still overrides the file, `--ftest` ignores it:
```bash
python buildWorkspace.py -c ggHcat -b bdt3 -y Run3 --wsdir WS_test --members families --order exponential=3   # a test
python -m fitlib.bkgOrders --from-run BIAS_bdt3_exp3 --chosen report   # record it (any environment)
python -m fitlib.bkgOrders                                             # the table
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 bdt3 bdt4 -y Run3 --members families   # every bin, its own orders
```
`--chosen` names the function the run supports (`report`: the report's
choice, null if none passed; default null), with an optional `--note`. It
is a record for now: the limit cards are still built from the envelope.
To see why a cell of that matrix fails, `biasDiagnose.py` (container)
plots, per truth and fit function, one toy with the S+B fit, the fitted
and the true background under the peak, and the cell's pull and μ_fit
distributions; `--asimov` fits each truth's Asimov instead and prints the
matrix of expected Biases (the shape difference alone, no toy scatter):
```bash
python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS
python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS --asimov
python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS --truth bern5 --fit bwz --toy 3
```

**The Run 2 core-PDF** (note Sec. 6.4.2), the model of the Run 2 ggH
result: one core shared by every bin (an envelope of BWZRedux,
FEWZ × Bern3 and exp2, three parameters each) times a Bernstein shape
modifier per bin, its order chosen by F-test. After `bkgFit.py` (conda):
```bash
python corePdfFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
```
then, in the container, its cards (`*_core`), the families cards for the
truths, the significance and the note's bias test:
```bash
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members core
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members families
combine -M Significance -m 125 -t -1 --expectSignal 1 -d WS_Run3/ggHcat_bdt_Run3_core.root -n _ggHcat_bdt_Run3_core_sig $OPTS
python -u biasStudy.py --mode core -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 2000 -j 10
```

## Outputs

In `WS_<year>/`, with `<tag>` = `<category>_<bin>_<year>`. Every script
reads and writes there unless `--wsdir` says otherwise.

| file | from | content |
|---|---|---|
| `Signal_<tag>_params.json` | `sigFit.py` | shape parameters, yield per mode (`yields`) |
| `MCcore_<tag>.json` | `mcCoreFit.py` | frozen MC cores, fit quality, MC tags per era |
| `Bkg_<tag>_params.json` | `bkgFit.py` | envelope, fits, background yield (`normalization.value`) |
| `Signal_/Bkg_<tag>_workspace.root` | `fitlib/makeWorkspaces.py` | models built with Combine's classes |
| `datacard_<tag>.txt`, `workspace_<tag>_workspace.root` | `fitlib/bwsHrare.py` | per-bin card |
| `datacard_<name>.txt`, `<name>.root` | `buildWorkspace.py` | combined card and workspace, e.g. `ggHcat_bdt_Run3` |
| `Yields_<name>.json` | `buildWorkspace.py` | signal per mode and total, background, per bin and summed |

- Combine writes `higgsCombine*.root` to `parametricfit/`.
- The bias study writes to `BIAS/<tag>/`.
- Plots go to `~/public_html/HmumuFits/{signal_fits,bkg_fits,bias}/<category>/`,
  and `~/public_html/HmumuFits/mc_core/` for `mcCoreFit.py`.

## What the scripts do

- **`sigFit.py`**: fits a double-sided Crystal Ball to each production mode's
  MC and freezes the shape.
  - `CMS_scale_m` and `CMS_res_m` stay floating as nuisances.
  - The shape is fitted on the 2022–2024 MC. The yield covers every data era:
    2025–2026 use 2024's yield per fb⁻¹ (`signal_yield_scales` in
    `fitlib/prepareFits.py`).
- **`mcCoreFit.py`**: fits the weighted Drell–Yan MC of each bin
  (`BKG_DY_TAGS` in `fitlib/prepareFits.py`: QCD DY, plus EWK Z in VBF,
  from samples generated with 105 < m_μμ < 160 GeV) over 110–150 GeV with three smooth cores, as flashgg does for ggH: 2Exp,
  2Pow, and the LO DY core × (1 + Cheb3). The values are frozen; only the
  shape is used, and only by `bkgFit.py --extra-models`.
  - `--all-bkg-mc` fits the total background MC (`BKG_MC_TAGS`) instead.
  - A core is frozen only if it passes a goodness-of-fit test against the
    MC: χ² with bins merged to ~9 effective entries each, p > 0.01 (the
    same test and cut as `bkgFit.py` on data, `fitlib/gof.py`). A bin with
    too little MC to test gets no MC cores.
- **`bkgFit.py`**: fits the sidebands (110–120 and 130–150 GeV). By
  default with the families of the Run 2 note, Sec. 5.3, every parameter
  floating on data:
  - eqs. 5.1–5.4 (`fitlib/bwz.py`): BWZ and BWZ × Bernstein as one nested
    family (`bwz`, `bwzbern1`–`4`), `bwzgamma`, `bwzredux1`–`3`;
  - eq. 5.5 (`fitlib/fewz.py`): FEWZ × Bernstein (`fewzbern1`–`4`). The
    FEWZ spline (`fitlib/fewz_spline.root`, copied from flashggFinalFit)
    is fixed; the Bernstein coefficients float;
  - eqs. 5.6–5.8: Bernstein, exponential and power-law sums (`bern`,
    `exp`, `pow`);
  - eqs. 5.9–5.11 (`fitlib/agnostic.py`): exponential + constant,
    power law + constant, Landau × Bernstein (`expconst`, `powconst`,
    `landbern1`–`4`). The Landau has its location at m_Z, as in the note,
    and its width **fixed** at 1 GeV (`agnostic.S_FIXED`): the window sees
    only its far tail, ~1/(m − m_Z)², which barely depends on the width,
    so a floating width was a near-flat direction (errors up to 300 GeV,
    status 1 fits, a landbern2 biased on its own toys in bdt0). The family
    starts at `landbern1`; `landbern<n>` has n free parameters. Each fit
    JSON records the width (`provenance.landau_width`), and
    `buildWorkspace.py` stops on a JSON fitted with another one.

  Every Bernstein polynomial (`bern`, `bwzbern`, `fewzbern`, `landbern`)
  has its first coefficient fixed to 1 and the others the **squares** of
  the fitted parameters, c_k = p_k² (p_k in [−5, 5]), as flashggFinalFit's
  `getBernstein`: the background can never go negative. With signed
  coefficients the toy fits of the bias study drove it below zero under
  the peak, traded against r, and Minuit failed. The JSONs store p_k and
  say so (`provenance.bernstein_coefficients`); `buildWorkspace.py` stops
  on a JSON from before, so rerun `bkgFit.py` (and `corePdfFit.py`).

  `--extra-models` adds the LO Drell–Yan core times exp(Chebyshev) or a
  power law (`dyexp`, `dypow`), and each frozen MC core times
  exp(Chebyshev) (`mcexp`, `mcpow`, `mcdy`).
  - The order of each family, the goodness-of-fit cut and the envelope
    are ours; the Run 2 note excerpt only asks for χ²/dof ≈ 1.
  - The F-test picks one order per family, over the orders that pass the
    goodness-of-fit cut (χ² p > 0.01): an order that fails it is skipped,
    never picked, and a family with no passing order is left out. The
    envelope is every family's pick. Failed fits are dropped, and a failed order ends its family:
    the order below it is kept, never one above the gap. Status 1 (a valid
    minimum whose covariance was forced positive-definite, e.g. BWZRedux's
    near-degenerate c, a, b) counts as converged and is flagged;
    `--strict-status` keeps status 0 only.
  - Each order is fitted twice, from its default start and from the fit of
    the order below (a Bernstein raised one degree reproduces it exactly),
    and the better fit is kept, so a higher order does not end in a worse
    local minimum. `(from the order below)` in the output marks where that
    start won.
  - The member with the lowest NLL + 0.5 × npar, as Combine compares them,
    is the default (`pdfindex` 0): the Asimov and the yield come from it.
  - The yield is extrapolated over 110–150 GeV.
- **`optimizeBins.py`**: the Run 2 note's category optimisation, adapted
  from `analysis/MACRO/optimize_categories.py`.
  - Z of a bin: the Asimov significance of the binned shape fit over
    110–150 GeV (0.25 GeV bins), the signal from MC (all modes) and the
    background a smooth fit (exp of a polynomial) to the background MC
    (`--bkg mc`, default, as the note; `mcCoreFit.py`'s samples) or to the
    data sidebands only (`--bkg data`, 120–130 GeV never read). The total
    is √ΣZ².
  - The grid is 1% steps of signal efficiency (`--grid quantile`, as the
    note) or `--step` in score. The search is exact for each number of
    bins; the recommended number is the last before one that gains under
    `--min-gain` (1%, the note's rule).
  - Every bin needs `--min-bkg` background events over 110–150 GeV
    (default 1000; and `--min-mc-raw` unweighted MC events). The purest bin
    tends to end on that limit, so compare a few values.
  - `--signal-parity odd` uses the odd signal events only, as the note;
    the default is all, since `sigFit.py` does not use the even ones only.
  - `--bkg-samples dy`: the Drell-Yan MC only, the default in `ggHcat`
    (`all` elsewhere; `--bkg-samples all` for every sample). Every snapshot is checked
    for `discrMVA` first; stale ones are listed and the run stops.
  - Plots in `<plotdir>/<cat>/` (default `~/public_html/HmumuFits/bin_scan`)
    for the recommended split (`--plot-nbins` for another): the score
    distributions with the boundaries and the current `SELMVA` ones
    (`_score[_log]`), Z against the number of bins (`_gain`), and each bin's
    background histogram with the fit the significance uses, χ²/ndf and the
    signal (`_fits_<k>bins`).
  - A guide, not the result: no background-shape uncertainty, no
    systematics. Check the candidates with the full chain.
- **`corePdfFit.py`**: the core-PDF, fitted to the sidebands of all bins at
  once.
  - Each core is first fitted alone to the summed bins, then core × SMF in
    every bin in one likelihood, the core parameters common to all bins.
  - The SMF order of each bin comes from an F-test in that simultaneous
    fit: from order 1, a bin's order goes up by one while 2ΔNLL gives
    p < 0.05, as in `bkgFit.py`. Each step starts from the order below
    raised by degree elevation. A bin gets the highest order any core
    needs, so its members all have the same parameters. This picks what the
    data need; the note chose its orders with the bias study, which
    `biasStudy.py --mode core` then checks (raise a failing bin with
    `--smf-order`).
  - Status 1 (a valid minimum whose Hessian was forced positive-definite)
    counts as converged: the core and the SMFs partly mimic each other, so
    the Hessian is near-singular by construction. `--strict-status` keeps
    status 0 only. A fit that stays above status 1 is retried with
    strategy 2, and left out if it still fails.
  - The cores, ordered by total NLL (no penalty, they all have three
    parameters), make the shared envelope; the best is index 0 and gives
    each bin's extrapolated yield.
  - Writes `Bkg_<tag>_core_params.json` per bin and the plots
    `core_<tag>_envelope.png`.
  - The bins share the core parameters (`<name>_<cat>_core_<year>`) and one
    index, `pdfindex_<cat>_core_<year>`; text2workspace merges the
    same-named objects of the bins' workspaces.
- **`fitlib/makeWorkspaces.py`**: rebuilds both models from the JSONs with Combine's
  classes. Nothing is refitted.
- **`fitlib/bwsHrare.py`**: a copy of `analysis/FITS/bwsHrare.py`.
  - Signal rates come from the workspace norms; the background is a free
    `rateParam`.
  - It adds the lumi and BR uncertainties, `CMS_scale_m` / `CMS_res_m` as
    `param 0 1`, and `pdfindex_<tag> discrete` (with `--members core`, the
    index all bins share, `--pdfIndex pdfindex_<cat>_core_<year>`, which
    the combined card declares once).
  - Shapes paths are relative to `parametricfit/`, so run combine from there.
- **`biasStudy.py`**: for each envelope member, generates toys from that
  member and fits them with the full envelope.
  - Bias = (μ_fit − μ_inj)/σ_μ. Every member needs |median Bias| < 0.20.
  - Toys come from the pre-fit model, so the blinded region is never fitted.
  - Finished jobs are skipped, so a crashed run resumes.
  - `--mode single` is the Run 2 note's version. The truths are every
    family's F-test pick, each passing the goodness of fit
    (`buildWorkspace.py --members families`, `*_families` files). Each truth's
    toys are fitted once per function with `pdfindex` frozen: a truth × fit
    matrix of the mean Bias. A function is usable if |Bias| < 0.20 against
    every truth; of those, the one with the highest expected significance
    (Asimov, background frozen to it) is chosen. Output in
    `<outdir>/<tag>_single/`, plot `bias_<tag>_<r>_matrix.png`. With
    several bins, also the note's Fig. 6.20 with a panel per truth:
    `bias_<cat>_<year>_<r>_single_bins.png`, the Bias against the BDT bin,
    a line per fit function.
    Each of these fits also freezes the other functions' parameters:
    Combine does that itself only while the index floats, and left floating
    they can make Minuit2 abort a whole job of toys.
  - **`biasDiagnose.py`** shows why a cell fails. Per (truth, fit), one
    plot in `<plotdir>/<cat>/bias_diag_<tag>_<r>[_asimov]/`: a toy (or
    the truth's Asimov) with the S+B fit of that function, its background
    and the truth's; per bin, the toy minus the fit, the fitted minus the
    true background and the injected signal (where the fitted background
    misses the truth under the peak, μ_fit makes up for it); and the
    cell's pulls and μ_fit from combine, with the toys stuck at an edge of
    the r range counted. Its fit is RooFit's, MH and the constrained
    nuisances at nominal, so μ_fit is close to combine's, not equal.
  - `--mode core` is the note's core-PDF test. The truths are the families
    every bin has, the same family in every bin (from the `*_families`
    cards); the fit is the core-PDF across the bins, its shared index
    floating. The signal is injected in one bin at a time, and allowed
    only there in the fit (multiSignalModel, the other bins' signal scaled
    to 0), then in all bins at once (`--core-tests`). Mean Bias, |Bias| <
    0.20 for every test and truth. Output in `<outdir>/<name>_core/`, plot
    `bias_<name>_core_<r>_summary.png`.

## Status (2026-10-29)

Expected results for ggHcat, all from Asimov:

| | incl 2024 | BDT bins 2024 | BDT bins Run 3 |
|---|---|---|---|
| median expected limit | r < 1.76 | r < 1.39 | r < 0.85 |
| expected significance | | 1.57σ | 2.33σ |

The significance scales less than √L between 2024 and Run 3; still to check.

- Bernstein orders stop at 5.
- `--algo singles` reports an interval that reaches the r range's edge as
  the edge itself, so with `--rMin 0` it misses the low-side error;
  `biasStudy.py` keeps `--algo singles` with a wide r range (`--r-width`).
- `analysis/FITS/combineCommand.sh` still uses the old `analysis/FITS/` layout.

## Options

**`sigFit.py`**
- `-c`, `-b`, `-s`: categories, bins and modes. All modes by default; keep it
  that way for the chain.
- `-y`: era or group, e.g. `2024`, `Run3`.
- `--wsdir` (default `WS_<year>`), `--plotdir`, `--pdf`.
- `--no-freeze`: leave the shape floating.
- `--bins-per-gev`: the fit's binning (default 10).
- `--selftest`: closure test; `--ngen`: its generated events (default 500000).

**`bkgFit.py`**
- `-c`, `-b`, `-y`, `--wsdir` (default `WS_<year>`), `--plotdir`, `--pdf`.
- `--all-run2`: every Run 2 family of Sec. 5.3, not only the six of the
  bias study.
- `--extra-models`: add `dyexp`/`dypow` and, with `mcCoreFit.py`'s
  output, `mcexp`/`mcpow`/`mcdy`.
- `--candidates`: fit exactly these members instead.
- `--strict-status`: Minuit status 0 only (default 0 or 1).
- `--single [MODEL]`: one function instead of the envelope, the best fit
  or `MODEL`, as the single-function bias test (`biasStudy.py --mode
  single`) fits. The JSON's `envelope` becomes `[MODEL]`, so the limit
  workspace gets a one-member multipdf; `family_choice` and
  `family_picks` keep every family's pick, so the `--members families`
  cards and the bias study are unchanged. It overwrites the envelope
  JSON in `--wsdir`.
- `--mc-core`, `--no-mc-core` (with `--extra-models`), `--bins-per-gev`.

**`corePdfFit.py`**
- `-c`, `-b` (the bins that share the core), `-y`, `--wsdir`, `--plotdir`,
  `--pdf`.
- `--smf-order`: fix the orders, one for every bin or one per bin,
  instead of the F-test (the note used 3 in ggH-cat0 and cat1, 2 in the
  others).
- `--smf-min-order` (default 1), `--smf-max-order` (default 4): the
  F-test's range.
- `--cores`: default `bwzredux3 fewzbern3 exp2`.
- `--strict-status`: Minuit status 0 only.

**`buildWorkspace.py`**: `-c`, `-b`, `-y`, `--wsdir` (default `WS_<year>`),
`--name`, `--dry-run`, `--members envelope|families|core` (`families`:
every family's F-test pick in the multipdf, as `*_families` files for
`biasStudy.py --mode single` and `--mode core`; `core`: the core-PDF of
`corePdfFit.py`, as `*_core` files; the envelope cards are not touched).
With `families`, every family has its own F-test pick in each bin, the
members the envelope chooses from, so an order can differ between bins.
`--fixed-bern-order` gives each Bernstein family (FEWZ × Bern, Landau ×
Bern, …) one order in every bin instead: its highest F-test pick over the
bins of `-b` that converged and passes the goodness of fit in every bin
(else the highest order that passes in every bin, else the highest pick).
`--order FAMILY=N` (alias `--bern-order`) fixes that family at N in every
bin, for any family with several orders: the Bernstein ones,
`exponential`, `power`, `bwzredux` (e.g. `--order fewzbern=4
exponential=3 power=3`); it overrides `--fixed-bern-order` for that
family. A bin where that order did not converge or fails the goodness of
fit, or that has no F-test pick of the family, leaves the family out
(`fitlib/makeWorkspaces.py` says so). `--lowest-order` takes instead, in
each bin, every family's lowest order that passes the goodness of fit
(where the F-test starts); it writes the same `_families` files, so give
it its own `--wsdir`.

**`biasStudy.py`**
- `-c`, `-b`, `-y`.
- `--carddir`: default `WS_<year>`. For old cards use
  `../analysis/FITS/workspaces`.
- `--outdir`, `--plotdir`.
- `--inject`: injected r, default 1.
- `--ntoys` (default 1000), `--toys-per-job` (100), `-j`.
- `--r-width`: the toy fits' r range, r_inj ± N σ_r from an Asimov fit
  (default 30), its lower edge kept where S + B ≥ 0. `--rrange`: a fixed
  range instead.
- `--threshold`: default 0.20.
- `--mode envelope|single|core`: the envelope floating (default), the Run 2
  single-function matrix, or the Run 2 core-PDF test.
- `--core-tests`: with `--mode core`, the bins to inject the signal in one
  at a time, and/or `all` (default every bin, then all).
- `--fit-models`: with `--mode single`, fit with these members only (all
  stay truths). The Run 2 note used Landau × Bernstein only as a truth.
- `--metric median|mean`: the quoted Bias. Median by default for the
  envelope (flashggFinalFit), mean for `single` and `core` (the Run 2 note).
- `--combine-opts`, `--seed`, `--force`, `--dry-run`, `--pdf`,
  `--only run|report`.
- `--only gof` (with `--mode single`): the χ² p-value of every toy fit, from
  the fit files.
- `--only prepare` (no fits) and `--only fit --truth I [--fit J]` (one test,
  from what prepare wrote): the stages `submitBias.py` runs on Slurm.

**`submitBias.py`**: the `biasStudy.py` options it passes on (`-c`, `-b`,
`-y`, `--mode single|envelope`, `--carddir`, `--outdir`, `--plotdir`,
`--inject`, `--ntoys`, `--toys-per-job`, `--seed`, `--combine-opts`,
`--r-width`, `--rrange`), and
`--partition` (default `submit`), `--time-prepare`, `--time-fit` (12 h),
`--time-report`, `--mem` (per CPU), `--prepare-cpus` (8), `--max-running`
(array `%N`), `--container`, `--no-report`, `--dry-run`.
