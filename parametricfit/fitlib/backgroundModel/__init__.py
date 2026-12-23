"""The background models, one module per group of families. The list of all
of them (members, orders, labels) is fitlib/pdfDefinitions.py, whose
create_bkg_pdf builds any one by name.

  empirical  Bernstein, exponential and power-law sums, exp/pow + constant,
             Landau x Bernstein (Run 2 note eqs. 5.6-5.11)
  bwz        the Breit-Wigner Z families (eqs. 5.1-5.4), and the Bernstein
             helpers the others use
  fewz       FEWZ spline x Bernstein (eq. 5.5); fewz_spline.root
  dyCore     dyexp, dypow: the LO Drell-Yan core (bkgFit.py --extra-models)
  mcCore     mcexp, mcpow, mcdy: cores fitted to the background MC
             (mcCoreFit.py, then bkgFit.py --extra-models)
  corePdf    the Run 2 core-PDF (Sec. 6.4.2): a core shared by the bins x a
             Bernstein shape modifier per bin (corePdfFit.py)
"""
