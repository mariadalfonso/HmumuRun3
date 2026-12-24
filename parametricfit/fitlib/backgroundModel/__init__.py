"""The background models. The list of all members, orders and labels is in
fitlib/pdfDefinitions.py; its create_bkg_pdf builds any one by name.

  empirical  Bernstein, exponential and power-law sums, exp/pow + constant,
             Landau x Bernstein (Run 2 note eqs. 5.6-5.11); epoly, powpoly
             (--extra-models)
  bwz        Breit-Wigner Z families (5.1-5.4), shared Bernstein helpers
  dyBern     fewzbern: FEWZ core x Bernstein (5.5); dyturbo_bern: the same
             with DYTurbo's (--extra-models)
  dyCore     dyexp, dypow: DYTurbo core (--extra-models)
  mcCore     mcexp, mcpow, mcdy: cores fitted to MC (--extra-models)
  corePdf    Run 2 core-PDF (Sec. 6.4.2), corePdfFit.py

integration.py sets how the ones written as formulas are normalised.
"""
