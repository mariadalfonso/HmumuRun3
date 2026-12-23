"""The CMS plot style: sizes, colours, labels and the helpers that draw them.
Importing it sets ROOT up for batch plots.
"""

import os

import ROOT

from . import config

ROOT.gROOT.SetBatch(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
# undefined pulls of empty bins: silence the Plotting topic
for _i in range(ROOT.RooMsgService.instance().numStreams()):
    ROOT.RooMsgService.instance().getStream(_i).removeTopic(ROOT.RooFit.Plotting)
ROOT.TH1.SetDefaultSumw2(True)

CMS_TEXT = "CMS"
CMS_EXTRA_TEXT = "Internal"
SQRT_S_TEV = 13.6

# CMS sizes, as fractions of the pad's top margin
CMS_TEXT_SIZE_FRAC = 0.75
EXTRA_OVER_CMS_TEXT_SIZE = 0.76
LUMI_TEXT_SIZE_FRAC = 0.6

# "CMS" to "Internal" for cms_label(scaled=True), in CMS text sizes: the
# default 0.10 NDC overlaps on square canvases
CMS_EXTRA_OFFSET = 2.4

CANVAS_W, CANVAS_H = 600, 600
RATIO_SPLIT = 0.30
RATIO_GUIDES = (1.2, 0.8)  # around 1
PULL_GUIDES = (2.0, -2.0)  # sigma
PAD_TOP_MARGIN = 0.08
PAD_BOTTOM_MARGIN = 0.13
PAD_LEFT_MARGIN = 0.15
PAD_RIGHT_MARGIN = 0.05

# lower-pad text is in pixels (font 43)
RATIO_X_TITLE_OFFSET = 1.0
RATIO_Y_TITLE_OFFSET = 1.4

# annotation sizes, as fractions of the upper pad's height
ANN_TEXT_SIZE = 0.040  # left block
PARAM_TEXT_SIZE = 0.040  # right block
LINE_SPACING = 1.35  # times the text size

DATA_MARKER_STYLE = 24
DATA_MARKER_SIZE = 0.8
DATA_LINE_WIDTH = 1

FIT_COLOR_RGB = (237, 41, 57)

PALETTE_RGB = [
    FIT_COLOR_RGB,
    (31, 78, 158),  # blue
    (34, 139, 34),      # green
    (230, 159, 0),      # orange
    (128, 64, 160),     # violet
    (0, 158, 176),      # teal
]

CAT_LABEL = {
    "ggHcat":  "ggH cat.",
    "VBFcat":  "VBF cat.",
    "VHcat":   "VH cat.",
    "VLcat":   "V+lepton cat.",
    "Zinvcat": "Z(#nu#nu) cat.",
    "TTHcat":  "t#bar{t}H cat.",
    "TTLcat":  "t#bar{t}+lepton cat.",
}
BIN_LABEL = {
    "incl": "inclusive",
    **{f"bdt{i}": f"BDT bin {i}" for i in range(10)},
    "":     "inclusive",
}
MODE_LABEL = {
    "ggH": "ggH",
    "qqH": "VBF",
    "VH":  "VH",
    "ttH": "t#bar{t}H",
}


def header_lines(label):
    """"{cat} {bin} {sig}" as annotation lines"""
    parts = label.split()
    if (len(parts) == 3 and parts[0] in CAT_LABEL
            and parts[1] in BIN_LABEL and parts[2] in MODE_LABEL):
        cat, binMVA, sig = parts
        return [
            "H #rightarrow #mu#mu",
            f"{CAT_LABEL[cat]} {BIN_LABEL[binMVA]}",
            f"Signal: {MODE_LABEL[sig]}",
        ]
    return ["H #rightarrow #mu#mu", label]


def fit_color():
    return ROOT.TColor.GetColor(*FIT_COLOR_RGB)


def color(i):
    """Overlay colour i"""
    return ROOT.TColor.GetColor(*PALETTE_RGB[i % len(PALETTE_RGB)])


def setup_style():
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetPadTickX(1)
    ROOT.gStyle.SetPadTickY(1)
    ROOT.gStyle.SetLabelFont(42, "xyz")
    ROOT.gStyle.SetTitleFont(42, "xyz")
    ROOT.gStyle.SetLegendBorderSize(0)
    ROOT.gStyle.SetHistLineColor(ROOT.kBlack)
    ROOT.gStyle.SetMarkerColor(ROOT.kBlack)
    ROOT.gStyle.SetLineColor(ROOT.kBlack)


def _short_side(pad):
    """min(width, height) / width of the pad in pixels"""
    w = pad.GetWw() * pad.GetAbsWNDC()
    h = pad.GetWh() * pad.GetAbsHNDC()
    return min(w, h) / w if w > 0 else None


def lumi_text(year, full_year=False, warn=True):
    lumi = config.get_lumi(year, full_year) if year else 0.0
    if warn and lumi <= 0:
        print(f"warning: no luminosity found for year tag '{year}'")
    if lumi > 0:
        return "%.1f fb^{-1} (%.1f TeV)" % (lumi, SQRT_S_TEV)
    return "(%.1f TeV)" % SQRT_S_TEV


def cms_label(pad, year, full_year=False, scaled=False, scale=1.0, warn=True):
    """"CMS Internal" top left, luminosity and energy top right.

    full_year: the data luminosity, not the signal MC's. scaled: "Internal"
    placed by CMS_EXTRA_OFFSET. scale: shrinks the header."""
    pad.cd()
    t = pad.GetTopMargin()
    l = pad.GetLeftMargin()
    r = pad.GetRightMargin()
    y = 1 - t + 0.2 * t
    size = CMS_TEXT_SIZE_FRAC * t * scale

    latex = ROOT.TLatex()
    latex.SetNDC()
    latex.SetTextAngle(0)
    latex.SetTextColor(ROOT.kBlack)

    latex.SetTextFont(61)
    latex.SetTextAlign(11)
    latex.SetTextSize(size)
    latex.DrawLatex(l, y, CMS_TEXT)

    if CMS_EXTRA_TEXT:
        f = _short_side(pad) if scaled else None
        dx = 0.10 if f is None else CMS_EXTRA_OFFSET * size * f
        latex.SetTextFont(52)
        latex.SetTextSize(EXTRA_OVER_CMS_TEXT_SIZE * CMS_TEXT_SIZE_FRAC * t
                          * scale)
        latex.DrawLatex(l + dx, y, CMS_EXTRA_TEXT)

    txt = lumi_text(year, full_year, warn)
    latex.SetTextFont(42)
    latex.SetTextAlign(31)
    latex.SetTextSize(LUMI_TEXT_SIZE_FRAC * t * scale)
    latex.DrawLatex(1 - r, y, txt)
    return latex


def canvas(name, width=CANVAS_W, right=PAD_RIGHT_MARGIN, ticks=False):
    c = ROOT.TCanvas(name, "", width, CANVAS_H)
    c.SetTopMargin(PAD_TOP_MARGIN)
    c.SetBottomMargin(PAD_BOTTOM_MARGIN)
    c.SetLeftMargin(PAD_LEFT_MARGIN)
    c.SetRightMargin(right)
    if ticks:
        c.SetTickx()
        c.SetTicky()
    return c


def make_canvas_pads(name):
    """Canvas with the upper and lower (ratio/pull) pads glued together"""
    c = ROOT.TCanvas(name, "", CANVAS_W, CANVAS_H)
    outer = ROOT.TPad(f"outer_{name}", "", 0, 0, 1, 1)
    outer.SetTickx(False)
    outer.SetTicky(False)
    outer.Draw()
    outer.cd()

    pad1 = ROOT.TPad(f"upper_{name}", "", 0.0, RATIO_SPLIT, 1.0, 1.0)
    pad1.SetTopMargin(PAD_TOP_MARGIN)
    pad1.SetBottomMargin(0.0)
    pad1.SetLeftMargin(PAD_LEFT_MARGIN)
    pad1.SetRightMargin(PAD_RIGHT_MARGIN)

    pad2 = ROOT.TPad(f"lower_{name}", "", 0.0, 0.0, 1.0, RATIO_SPLIT)
    pad2.SetTopMargin(0.0)
    pad2.SetBottomMargin(PAD_BOTTOM_MARGIN / RATIO_SPLIT)
    pad2.SetLeftMargin(PAD_LEFT_MARGIN)
    pad2.SetRightMargin(PAD_RIGHT_MARGIN)

    pad1.Draw()
    pad2.Draw()
    return c, outer, pad1, pad2


def _style_ratio_axis(axis, offset):
    axis.SetTitleFont(43)
    axis.SetLabelFont(43)
    axis.SetTitleSize(24)
    axis.SetLabelSize(20)
    axis.SetTitleOffset(offset)


def style_axes(obj, xoff=1.15, yoff=1.60):
    _style_ratio_axis(obj.GetXaxis(), xoff)
    _style_ratio_axis(obj.GetYaxis(), yoff)


def _style_lower_marker(obj, line_width=True):
    obj.SetMarkerStyle(DATA_MARKER_STYLE)
    obj.SetMarkerSize(DATA_MARKER_SIZE)
    obj.SetMarkerColor(ROOT.kBlack)
    obj.SetLineColor(ROOT.kBlack)
    if line_width:
        obj.SetLineWidth(DATA_LINE_WIDTH)


def latex(size, font=42, align=None, ndc=True):
    t = ROOT.TLatex()
    if ndc:
        t.SetNDC()
    t.SetTextFont(font)
    t.SetTextSize(size)
    if align is not None:
        t.SetTextAlign(align)
    return t


def legend(x1, y1, x2, y2, size=None, font=42):
    leg = ROOT.TLegend(x1, y1, x2, y2)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(font)
    if size is not None:
        leg.SetTextSize(size)
    return leg


def text_lines(lines, x, y, size=ANN_TEXT_SIZE, dy=None):
    """Draw lines top-down from (x, y) in NDC."""
    t = latex(size)
    dy = LINE_SPACING * size if dy is None else dy
    for i, line in enumerate(lines):
        t.DrawLatex(x, y - i * dy, line)
    return t


def save(c, outbase, pdf=False):
    os.makedirs(os.path.dirname(outbase) or ".", exist_ok=True)
    c.SaveAs(outbase + ".png")
    if pdf:
        c.SaveAs(outbase + ".pdf")
