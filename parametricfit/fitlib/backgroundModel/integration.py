"""How the background PDFs are normalised: RooFit integrates the ones written
as formulas (RooGenericPdf) numerically, and its default is too coarse.

    set_integration_precision  its standard integrator, to INT_EPS
    use_bin_integrator         a fixed midpoint rule, for dyCoreCompare.py's
                               splines

Both are stored in workspaces with the pdf.
Exponentials and Bernsteins have exact integrals and need neither.
"""

from ROOT import RooFit, RooMsgService

INT_EPS = 1e-10  # RooFit's 1e-7 leaves up to 4e-5
INT_METHOD = "RooBinIntegrator"
INT_BINS = 4000  # 0.01 GeV over 110-150


def use_bin_integrator(pdf):
    """Integrate pdf on INT_BINS fixed bins"""
    cfg = pdf.specialIntegratorConfig(True)
    cfg.method1D().setLabel(INT_METHOD)
    cfg.getConfigSection(INT_METHOD).setRealValue("numBins", INT_BINS)
    return pdf


def set_integration_precision(pdfs):
    """Integrate the RooGenericPdfs among pdfs to INT_EPS, but for those with
    an integrator of their own"""
    for pdf in pdfs:
        if (pdf.InheritsFrom("RooGenericPdf")
                and not pdf.specialIntegratorConfig()):
            cfg = pdf.specialIntegratorConfig(True)
            cfg.setEpsRel(INT_EPS)
            # either tolerance stops the integral, and m^-20 is ~1e-41
            cfg.setEpsAbs(1e-100)


_QUIET = False


def quiet_bin_integrator():
    """Hide RooFit's Integration warnings, keep the errors: RooBinIntegrator
    warns at every integral it builds. Call once per process."""
    global _QUIET
    if _QUIET:
        return
    ms = RooMsgService.instance()
    for i in range(ms.numStreams()):
        st = ms.getStream(i)
        if st.minLevel <= RooFit.WARNING:
            st.removeTopic(RooFit.Integration)
    ms.addStream(RooFit.ERROR, RooFit.Topic(RooFit.Integration))
    _QUIET = True
