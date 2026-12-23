"""Shared code of the parametric-fit chain.

Settings and inputs
  config           fit window, binning, modes per category, lumi, JSON I/O
  bdtBins          the BDT-bin cuts (SELMVA) and the check of a fit's cut
  prepareFits      input files and mass histograms, eras and luminosities
  style            CMS plot style and labels; sets ROOT up for batch plots

Models and fits
  signal           the signal fit (fit_one) and its plots (plot_fit)
  pdfDefinitions   the signal PDF, and the list of background families with
                   their orders and labels
  backgroundModel/ the background PDFs, one module per group of families
  gof              the binned chi2 goodness of fit
  toyGof           the same for the bias study's toy fits

Background selection
  bkgTable         the Run 2 note's Table 6.13 from bkgFit.py's output
  bkgOrders        each bin's selected orders (bkg_orders.json)

Steps of buildWorkspace.py
  makeWorkspaces   rebuild the models for Combine
  bwsHrare         write the datacard

Import from parametricfit/ (from fitlib import pdfDefinitions); run the
steps as modules, e.g. python -m fitlib.makeWorkspaces.
"""
