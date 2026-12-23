"""
gof.py -- the binned chi2 goodness of fit, of bkgFit.py (sidebands vs data),
mcCoreFit.py (full window vs the background MC) and, in the second half,
of the bias study's toy fits.
"""

import math

import ROOT

# Goodness of fit: keep a candidate whose chi2 p-value exceeds this.
GOF_THRESHOLD = 0.01

# content/sqrt(sum err^2) a chi2 bin must reach; bins below it are merged
# with their neighbours first, or the sparse 130-150 tail gives residuals
# that are not chi2-distributed. For weighted MC it is sqrt(N_eff): ~9
# effective entries per bin. 0 disables merging.
CHI2_MIN_BIN_SIGNIFICANCE = 3.0


def merge_chi2_bins(h_data, h_pdf, blind_lo, blind_hi, threshold):
    """Merge low-significance bins, then chi2 over what is left.

      * Bins are accumulated until data/sqrt(sum err^2) reaches
        `threshold`, then emitted as one merged bin, so no chi2 bin is
        built from a handful of events.
      * The blinded window SPLITS the histogram into segments and merging
        never spans it -- otherwise a bin from the low sideband could be
        merged with one from the high sideband, 20 GeV away.
      * A leftover at the end of a segment that does not reach the
        threshold is merged BACKWARDS into the previous bin of that same
        segment, rather than emitted under-populated or dropped.

    Returns (chi2, n_merged_bins).
    """
    bins = []                      # (data, pdf, err2)
    cur = [0.0, 0.0, 0.0]
    segment_start = 0

    def has_current():
        return cur[2] > 0.0 or abs(cur[0]) > 1e-6 or abs(cur[1]) > 1e-6

    def passes():
        if cur[2] <= 0.0:
            return False
        if threshold <= 0.0:
            return True
        if abs(cur[0]) < 1e-6:
            return False
        return cur[0] / cur[2] ** 0.5 >= threshold

    def emit():
        if has_current() and cur[2] > 0.0:
            bins.append(tuple(cur))
        cur[0] = cur[1] = cur[2] = 0.0

    def flush_segment():
        if not has_current():
            return
        if not passes() and len(bins) > segment_start:
            d, p, e = bins[-1]
            bins[-1] = (d + cur[0], p + cur[1], e + cur[2])
            cur[0] = cur[1] = cur[2] = 0.0
            return
        emit()

    ax = h_data.GetXaxis()
    go_blind = (blind_lo < blind_hi
                and (blind_lo > ax.GetXmin() or blind_hi < ax.GetXmax()))

    for i in range(1, h_data.GetNbinsX() + 1):
        c = h_data.GetBinCenter(i)
        if go_blind and blind_lo < c < blind_hi:
            flush_segment()
            segment_start = len(bins)
            continue
        cur[0] += h_data.GetBinContent(i)
        cur[1] += h_pdf.GetBinContent(i)
        cur[2] += h_data.GetBinError(i) ** 2
        if passes():
            emit()

    flush_segment()

    chi2 = sum(((d - p) / e ** 0.5) ** 2 for d, p, e in bins if e > 0)
    return chi2, len(bins)


def chi2_test(h_data, h_pdf, blind_lo, blind_hi, nfree,
              threshold=CHI2_MIN_BIN_SIGNIFICANCE):
    """merge_chi2_bins, with ndf = merged bins - nfree and the p-value
    (0 without a degree of freedom). Returns {chi2, ndf, chi2_ndf, pvalue,
    n_bins}."""
    chi2, nbins = merge_chi2_bins(h_data, h_pdf, blind_lo, blind_hi,
                                  threshold)
    ndf = nbins - nfree
    p = ROOT.TMath.Prob(chi2, ndf) if ndf > 0 else 0.0
    return {"chi2": chi2, "ndf": ndf,
            "chi2_ndf": chi2 / ndf if ndf > 0 else -1.0,
            "pvalue": p, "n_bins": nbins}


def pdf_histogram(x, h_data, pdf, norm, name):
    """Expectation per bin on h_data's binning, as a TH1 for the merge:
    norm * pdf.getVal(x) * binwidth at each bin centre, pdf normalised
    over x's full window. x's value is restored."""
    h = h_data.Clone(name)
    h.SetDirectory(0)
    h.Reset()
    nset = ROOT.RooArgSet(x)
    saved = x.getVal()
    for i in range(1, h_data.GetNbinsX() + 1):
        x.setVal(h_data.GetBinCenter(i))
        h.SetBinContent(i, norm * pdf.getVal(nset)
                        * h_data.GetBinWidth(i))
    x.setVal(saved)
    return h


# ---------------------------------------------------------------------------
# The bias study's toy fits (biasStudy.py, biasDiagnose.py): the S+B
# expectation at the fit's best point against the toy, over the full window.
#
# biasStudy.py --mode single runs each toy fit with Combine's
# --trackParameters on the fit's floating parameters, so the best-fit row of
# the fit file holds the point; the workspace (RooMultiPdfs: needs the
# Combine library) is set to it toy by toy.
#
#     ndf = merged bins - (free parameters + 1 for r)
#
# the free parameters being the fit function's shape parameters and the
# background normalisation; the constrained nuisances (muon scale and
# resolution) float too but are not counted, their constraint holds them.
# ---------------------------------------------------------------------------
BIN_GEV = 1.0           # chi2 bins (bkgFit.py's are 0.1 GeV); both merged
                        # by significance
NSUB = 5                # expectation: midpoints of NSUB slices per bin
TRACKED = "trackedParam_"
Q_BEST = -1.0           # quantileExpected of the best-fit row


def find_add(pdf, multi):
    """The extended RooAddPdf with a term that holds `multi`, under pdf
    (a RooSimultaneous of one channel, a RooProdPdf with the constraints,
    or the RooAddPdf itself)."""
    return next((add for add in channel_adds(pdf)
                 if any(p.dependsOn(multi) for p in add.pdfList())), None)


class Channel:
    """The S+B expectation of one channel per chi2 bin.

    x      the observable
    terms  [(pdf, yield)] of the channel's extended S+B RooAddPdf
    vars   every RooRealVar of the workspace, by name
    edges  the chi2 bin edges, BIN_GEV wide across x's range
    """

    def __init__(self, x, add, variables):
        self.x = x
        self.nset = ROOT.RooArgSet(x)
        self.terms = list(zip(add.pdfList(), add.coefList()))
        self.vars = variables
        lo, hi = x.getMin(), x.getMax()
        n = max(1, int(round((hi - lo) / BIN_GEV)))
        self.edges = [lo + k * (hi - lo) / n for k in range(n + 1)]
        self.step = (hi - lo) / float(n * NSUB)
        self.grid = [lo + (k + 0.5) * self.step for k in range(n * NSUB)]

    def set_point(self, values):
        """Set the named parameters (those the workspace has)."""
        for name, val in values.items():
            v = self.vars.get(name)
            if v is not None:
                v.setVal(val)

    def expected(self):
        """Expected events per chi2 bin at the current point."""
        dens = [0.0] * len(self.grid)
        for pdf, coef in self.terms:
            n = coef.getVal()
            for k, v in enumerate(self.grid):
                self.x.setVal(v)
                dens[k] += n * pdf.getVal(self.nset)
        return [sum(dens[b * NSUB:(b + 1) * NSUB]) * self.step
                for b in range(len(self.edges) - 1)]

    def binned(self, data, name="h_toy"):
        """The data (a RooDataSet or RooDataHist) in the chi2 bins, with
        sqrt(N) errors."""
        return binned(data, self.x, self.edges, name)


def binned(data, x, edges, name):
    """The data (a RooDataSet or RooDataHist) in x, as a TH1D with the
    uniform bins of `edges` and sqrt(N) errors."""
    h = ROOT.TH1D(name, "", len(edges) - 1, edges[0], edges[-1])
    h.SetDirectory(0)
    xname = x.GetName()
    for i in range(data.numEntries()):
        row = data.get(i)
        h.Fill(row.getRealValue(xname), data.weight())
    for b in range(1, h.GetNbinsX() + 1):
        h.SetBinError(b, math.sqrt(max(h.GetBinContent(b), 0.0)))
    return h


def chi2_pvalue(h_data, expected, npar, threshold=None):
    """(chi2, ndf, p) of the data against the expectation per bin, bins
    merged as bkgFit.py merges them (no blinded window: the toy fit sees
    every bin)."""
    threshold = (CHI2_MIN_BIN_SIGNIFICANCE if threshold is None
                 else threshold)
    h_exp = h_data.Clone(h_data.GetName() + "_exp")
    h_exp.SetDirectory(0)
    for b, e in enumerate(expected):
        h_exp.SetBinContent(b + 1, e)
    r = chi2_test(h_data, h_exp, 0.0, 0.0, npar, threshold)
    return r["chi2"], r["ndf"], r["pvalue"]


def read_tracked(path, names):
    """{iToy: {name: value, "r": r}} at the best fit of each toy of a
    Combine fit file written with --trackParameters `names`. Returns None
    if the file has none of those branches (a fit made without them)."""
    out = {}
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        return {}
    t = f.Get("limit")
    if not t:
        f.Close()
        return {}
    have = [n for n in names if t.GetBranch(TRACKED + n)]
    if names and not have:
        f.Close()
        return None
    for _ in t:
        if abs(float(t.quantileExpected) - Q_BEST) > 1e-3:
            continue
        row = {n: float(getattr(t, TRACKED + n)) for n in have}
        row["r"] = float(t.r)
        out[int(t.iToy)] = row
    f.Close()
    return out


def toys_gof(channel, toys_path, rows, npar):
    """{iToy: (chi2, ndf, p)} for the toys of toys_path at the points
    `rows` (read_tracked)."""
    out = {}
    f = ROOT.TFile.Open(toys_path)
    if not f or f.IsZombie():
        return out
    for k, values in sorted(rows.items()):
        ds = f.Get(f"toys/toy_{k}")
        if not ds:
            continue
        channel.set_point(values)
        h = channel.binned(ds, f"h_toy_{k}")
        out[k] = chi2_pvalue(h, channel.expected(), npar)
    f.Close()
    return out


def median(v):
    """The median of v, nan if empty."""
    s = sorted(v)
    n = len(s)
    if n == 0:
        return float("nan")
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def summarize_p(pvalues, threshold=GOF_THRESHOLD):
    """The p-values of one cell's toys: their number, median and the
    fraction above the goodness-of-fit threshold."""
    ps = list(pvalues)
    n = len(ps)
    if not n:
        return {"n": 0}
    return {"n": n, "median_p": median(ps), "threshold": threshold,
            "frac_pass": sum(1 for p in ps if p > threshold) / float(n)}


# ---------------------------------------------------------------------------
# the lowest r the fits may reach
# ---------------------------------------------------------------------------

FLOOR_STEP_GEV = 0.05   # grid the S+B >= 0 limit is found on


def channel_adds(pdf):
    """Every channel's extended S+B RooAddPdf under pdf (model_s: a
    RooSimultaneous of channels, or one channel with its constraints)."""
    if (pdf.InheritsFrom("RooAddPdf")
            and pdf.coefList().getSize() == pdf.pdfList().getSize()):
        return [pdf]
    out = []
    if pdf.InheritsFrom("RooSimultaneous"):
        for label in (str(s.first) for s in pdf.indexCat().states()):
            sub = pdf.getPdf(label)
            if sub:
                out += channel_adds(sub)
    elif pdf.InheritsFrom("RooProdPdf"):
        for p in pdf.pdfList():
            out += channel_adds(p)
    return out


def r_floor(w, poi="r"):
    """The lowest r at which S + B stays >= 0 everywhere: -min of B(x) /
    S(x) over the channels and x, S the signal at r = 1 (the terms whose
    yield depends on r) and B the rest, every RooMultiPdf member in turn,
    all at the workspace's (pre-fit) values. None if there is no signal.
    Below it a fit meets a negative expectation: the likelihood is not
    defined there."""
    r = w.var(poi)
    model = w.pdf("model_s")
    obs = w.set("observables")
    if not r or not model or not obs:
        return None
    saved = r.getVal()
    r.setVal(1.0)
    worst = None
    for add in channel_adds(model):
        xs = [v for v in add.getObservables(obs)
              if v.InheritsFrom("RooRealVar")]
        if len(xs) != 1:
            continue
        x = xs[0]
        nset = ROOT.RooArgSet(x)
        sig = [(p, c) for p, c in zip(add.pdfList(), add.coefList())
               if c.dependsOn(r)]
        bkg = [(p, c) for p, c in zip(add.pdfList(), add.coefList())
               if not c.dependsOn(r)]
        if not sig or not bkg:
            continue
        n = int(round((x.getMax() - x.getMin()) / FLOOR_STEP_GEV))
        grid = [x.getMin() + (k + 0.5) * (x.getMax() - x.getMin()) / n
                for k in range(n)]
        saved_x = x.getVal()
        s_of = []
        for v in grid:
            x.setVal(v)
            s_of.append(sum(c.getVal() * p.getVal(nset) for p, c in sig))
        smax = max(s_of)
        # each background term as itself, or each member of a RooMultiPdf
        choices = [[p] if not p.InheritsFrom("RooMultiPdf") else
                   [p.getPdf(i) for i in range(p.getNumPdfs())]
                   for p, _ in bkg]
        combos = [[]]
        for ch in choices:
            combos = [c + [m] for c in combos for m in ch]
        for combo in combos:
            for v, s in zip(grid, s_of):
                if s <= 1e-6 * smax:
                    continue
                x.setVal(v)
                b = sum(c.getVal() * m.getVal(nset)
                        for m, (_, c) in zip(combo, bkg))
                worst = b / s if worst is None else min(worst, b / s)
        x.setVal(saved_x)
    r.setVal(saved)
    return None if worst is None else -worst
