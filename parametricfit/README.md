# Parametric fit framework

H→μμ dimuon-mass fits: signal shapes from MC, a background envelope from the
data sidebands, and the Combine inputs built from them. Every script's
`--help` lists its options; this page is the workflow.

## Environments

| | fits (`sigFit.py`, `mcCoreFit.py`, `bkgFit.py`, `corePdfFit.py`, `optimizeBins.py`) | everything else |
|---|---|---|
| where | conda (`pyenv`) | Combine container (v9.2.1) |
| why | needs ROOT ≥ 6.28 | needs the Combine libraries (ROOT 6.22) |

Enter the container from a clean shell, or conda's ROOT leaks in and
`RooDoubleCBFast` fails to load. Run everything from `parametricfit/`.
```bash
conda deactivate
singularity shell --cleanenv -B /work -B /ceph --nv /work/submit/jaeyserm/software/docker/combine-standalone_v9.2.1.sif
```

## Layout

| where | what |
|---|---|
| top level | the chain: `sigFit.py`, `mcCoreFit.py`, `bkgFit.py`, `corePdfFit.py`, `buildWorkspace.py`, `biasStudy.py` (`biasDiagnose.py`: why a bias cell fails; `submitBias.py`: on Slurm; `bkgOrders.py`: records the orders it selects); `optimizeBins.py`: the BDT bins; `dyCoreCompare.py`: the old FEWZ spline against the FEWZ and DYTurbo DY shapes |
| `fitlib/` | shared code (list in `fitlib/__init__.py`); data: `dyturbo_smooth.csv` (the core of `dyexp`/`dypow`/`dyturbo_bern`), `fewz_smooth.csv` (that of `fewzbern`), `bdt_bins.json` (`optimizeBins.py --apply`), `bkg_orders.json` (`bkgOrders.py`) |
| `fitlib/backgroundModel/` | the background PDFs, one module per group of families (list in its `__init__.py`), and `fewz_spline.root` (`dyCoreCompare.py` only) |
| `studies/` | side studies of the signal shape, run as modules: `python -m studies.fitEtaBins 2024` |

## Workflow

Example: ggHcat, three BDT bins, full Run 3 (`-b incl` for one bin). Every
step reads and writes `WS_<year>/` unless `--wsdir` says otherwise.

**0. BDT bins** (conda, optional): the `discrMVA` boundaries that maximise
the expected significance (Run 2 note AN-2019/124, Sec. 6.2). `--apply`
writes the recommended split to `fitlib/bdt_bins.json`, which every fit then
uses; commit it and rerun everything downstream in a new `--wsdir`. A guide:
no background-shape uncertainty or systematics.
```bash
python optimizeBins.py -c ggHcat -y Run3            # look
python optimizeBins.py -c ggHcat -y Run3 --apply    # use the recommended split
```
The fits record their cut (`provenance.selection`); later steps stop on an
input made with another cut.

**1. Fits** (conda)
```bash
python sigFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
for b in bdt0 bdt1 bdt2; do python bkgFit.py -c ggHcat -b $b -y Run3; done
```
- `sigFit.py`: a double-sided Crystal Ball per production mode, shape frozen
  (`CMS_scale_m`, `CMS_res_m` float as nuisances). Shape from the 2022–2024
  MC; 2025–2026 use 2024's yield per fb⁻¹.
- `bkgFit.py`: fits the sidebands (110–120, 130–150 GeV) with the six
  families of the note's single-function bias study (Sec. 6.4.1): BWZRedux,
  BWZGamma, FEWZ × Bern, S-exp, S-pow, Landau × Bern. `--all-run2` adds
  BWZ × Bern and Bernstein (Sec. 5.3); `--extra-models` adds
  `dyexp`/`dypow`/`dyturbo_bern` (DYTurbo core), `epoly`/`powpoly`
  (`dyexp`/`dypow` without the core) and, after `mcCoreFit.py`,
  `mcexp`/`mcpow`/`mcdy`. Look for `CHECK THIS FIT` in the output. Each run also redraws the note's Table 6.13 over the bins fitted
  so far.

How `bkgFit.py` chooses:
- One order per family by F-test, among the orders that pass the χ²
  goodness of fit (p > 0.01); a failed order ends its family. The envelope
  is every family's pick; the lowest NLL + 0.5 × npar is the default
  (`pdfindex` 0) and gives the Asimov and the yield.
- Status 1 counts as converged (flagged; `--strict-status` for 0 only).
  Each order is fitted from its default start and from the order below,
  and the better fit is kept.
- Bernstein coefficients are squares, c_k = p_k², so the background cannot
  go negative (toy fits drove signed ones below zero under the peak).
- The Landau of Landau × Bern sits at m_Z with its width fixed at 1 GeV: the
  window sees only its tail, so a floating width was a flat direction.

**2. Cards and workspace** (container)
```bash
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
```
Runs `fitlib/makeWorkspaces.py` for each bin (the models rebuilt from the
JSONs with Combine's classes, nothing refitted; then the card, background a
free `rateParam`), `combineCards.py` and `text2workspace.py`, then prints the yields and the commands of step 3. `--dry-run` only prints.

**3. Limit and significance** (container). Always `-t -1`: the workspace
holds the unblinded data.
```bash
OPTS="--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams \
  --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints \
  --X-rtd MINIMIZER_multiMin_maskChannels=2"
combine -M AsymptoticLimits -m 125 -t -1 --run expected --rMin 0 -d WS_Run3/ggHcat_bdt_Run3.root -n _ggHcat_bdt_Run3 $OPTS
combine -M Significance -m 125 -t -1 --expectSignal 1 -d WS_Run3/ggHcat_bdt_Run3.root -n _ggHcat_bdt_Run3_sig $OPTS
```

**4. Bias study** (container). Bias = (μ_fit − μ_inj)/σ_μ; usable if
|Bias| < 0.20. Toys come from the pre-fit model; finished jobs are skipped,
so a crashed run resumes.

The envelope (default): toys from each member, fitted with the envelope,
median Bias.
```bash
python -u biasStudy.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 1000 -j 10
python biasStudy.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --only report   # replot only
```
The note's single-function study (`--mode single`): every family's pick as a
truth, each fitted with one function at a time; a truth × fit matrix of the
mean Bias. A function is usable if it passes against every truth; the
usable one with the highest expected significance is chosen.
```bash
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members families
python -u biasStudy.py --mode single -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 2000 -j 10
```
On Slurm (submit node, any environment): a prepare job per bin, an array of
one task per (truth, fit), then the report. Scripts and logs in
`<outdir>/slurm/`; resubmitting redoes only what is missing. Give each run
its own `--plotdir`, or runs overwrite each other's plots.
```bash
python submitBias.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 1000 --outdir BIAS
```
**Orders per bin.** When a bin needs other orders than its F-test picks,
test them in a copy of the cards (`--order` sets a family's order in every
bin of `-b`), then record the run that settles the bin in
`fitlib/bkg_orders.json` and commit it. From then on `--members families`
builds each bin with its own orders (`--order` overrides the file, `--ftest`
ignores it):
```bash
python buildWorkspace.py -c ggHcat -b bdt3 -y Run3 --wsdir WS_test --members families --order exponential=3   # a test
python bkgOrders.py --from-run BIAS_bdt3_exp3 --chosen report   # record it (any environment)
python bkgOrders.py                                             # the table
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 bdt3 bdt4 -y Run3 --members families
```
`--chosen` is a record only: the limit cards are still built from the
envelope.

**Why a cell fails**: `biasDiagnose.py` plots, per truth and fit, one toy (or
with `--asimov` the truth's Asimov) with the S+B fit, the fitted and true
background under the peak, and the cell's pull and μ_fit distributions. Its
fit is RooFit's with the nuisances at nominal, so μ_fit is close to
combine's, not equal.
```bash
python biasDiagnose.py -c ggHcat -b bdt0 -y Run3 --outdir BIAS --asimov --r-width 30
```

**The Run 2 core-PDF** (note Sec. 6.4.2): one core shared by every bin (an
envelope of BWZRedux, FEWZ × Bern3 and exp2) times a Bernstein shape
modifier per bin, its order from an F-test in the simultaneous fit. Fit it
in conda, then build and test it in the container:
```bash
python corePdfFit.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members core
python buildWorkspace.py -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --members families
combine -M Significance -m 125 -t -1 --expectSignal 1 -d WS_Run3/ggHcat_bdt_Run3_core.root -n _ggHcat_bdt_Run3_core_sig $OPTS
python -u biasStudy.py --mode core -c ggHcat -b bdt0 bdt1 bdt2 -y Run3 --ntoys 2000 -j 10
```

## Outputs

In `WS_<year>/`, `<tag>` = `<category>_<bin>_<year>`:

| file | from | content |
|---|---|---|
| `Signal_<tag>_params.json` | `sigFit.py` | shape parameters, yield per mode |
| `MCcore_<tag>.json` | `mcCoreFit.py` | frozen MC cores |
| `Bkg_<tag>_params.json` | `bkgFit.py` | every fit, the envelope, F-test picks, background yield |
| `Signal_/Bkg_<tag>_workspace.root` | `fitlib/makeWorkspaces.py` | models built with Combine's classes |
| `datacard_<tag>.txt`, `workspace_<tag>_workspace.root` | `fitlib/makeWorkspaces.py` | per-bin card |
| `datacard_<name>.txt`, `<name>.root`, `Yields_<name>.json` | `buildWorkspace.py` | combined card and workspace, yields |

`--members families` and `core` write the same files with `_families` /
`_core`. Combine writes `higgsCombine*.root` to `parametricfit/`; the bias
study writes to `--outdir`; plots go to `~/public_html/HmumuFits/`.

## Status (2026-10-29)

Expected results for ggHcat, all from Asimov:

| | incl 2024 | BDT bins 2024 | BDT bins Run 3 |
|---|---|---|---|
| median expected limit | r < 1.76 | r < 1.39 | r < 0.85 |
| expected significance | | 1.57σ | 2.33σ |

- The significance scales less than √L between 2024 and Run 3; to check.
- `--algo singles` reports an interval reaching the r range's edge as the
  edge, so `biasStudy.py` uses a wide r range (`--r-width`).
- `analysis/FITS/combineCommand.sh` still uses the old `analysis/FITS/`
  layout; for those cards pass `biasStudy.py --carddir ../analysis/FITS/workspaces`.
