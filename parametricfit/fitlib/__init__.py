"""Shared code of the parametric-fit chain.

  config          fit window, binning, modes per category, lumi, git commit
  bdtBins         the BDT-bin cuts (SELMVA) and the check of a fit's cut
  style           CMS plot style and labels; sets ROOT up for batch plots
  signal          the signal fit (fit_one) and its plots (plot_fit)
  pdfDefinitions  signal and background PDFs, the candidate list
  dyCore          the Drell-Yan core families, dyexp and dypow
  bwz             the Breit-Wigner Z families of the Run 2 note (eqs. 5.1-5.4)
  fewz            FEWZ spline x Bernstein (Run 2 note eq. 5.5); fewz_spline.root
  agnostic        exp/pow + constant, Landau x Bernstein (Run 2 note eqs. 5.9-5.11)
  mcCore          background families on a core fitted to the background MC
  corePdf         the Run 2 core-PDF (note Sec. 6.4.2): a core shared by the
                  bins x a Bernstein shape modifier per bin
  gof             the binned chi2 goodness of fit (bkgFit.py, mcCoreFit.py)
  toyGof          the same goodness of fit for the bias study's toy fits
  bkgTable        the Run 2 note's Table 6.13 from bkgFit.py's output
  prepareFits     input histograms, eras and luminosities
  makeWorkspaces  step of buildWorkspace.py: rebuild the models for Combine
  bwsHrare        step of buildWorkspace.py: write the datacard

Import from parametricfit/ (from fitlib import pdfDefinitions); run the two
steps as modules, e.g. python -m fitlib.makeWorkspaces, as
buildWorkspace.py does.
"""
