"""Geometric quantities derived from a metric: connection, curvature and the
dimension-four curvature invariants."""

from .progress import DiscreteProgressBar


def calculateGeometricStruct(g, verbose=True):
    """Calculate all tensors derived from the metric required for the describing GR

    Calculates from the metric:
        1) The affine connection 
        2) Ricci-Tensor
        3) Ricci-Scalar
        3) Weyl-tensor
    """

    #init a progress bar
    if verbose==True:
        prog_bar = DiscreteProgressBar(5, "Calculating terms :")

    #perform calculations
    geom = {}
    geom["g"] = g.copy()
    geom["g"].set_name(latex_name=g._latex_name) 
    if verbose==True:
        prog_bar.progress()

    geom["nabla"] = g.connection()                   #∇
    if verbose==True:
        prog_bar.progress()
    
    geom["Ric"] = g.ricci().up(g)                    #R^{ab}
    geom["Ric"].set_name(latex_name=r" Ric["+g._latex_name+r"]^2_0")
    if verbose==True:
        prog_bar.progress()

    geom["R"] = g.ricci_scalar()
    geom["R"].set_name(latex_name=r" R["+g._latex_name+r"]")          #R
    if verbose==True:
        prog_bar.progress()

    geom["C"] = g.weyl().up(g)                       #C^{abcd}
    geom["C"].set_name(latex_name= r"C["+g._latex_name+r"]^4_0")
    if verbose==True:
        prog_bar.progress()

    return geom

def calculateInvariants(geom, verbose=True):

    if verbose==True:
        prog_bar = DiscreteProgressBar(6, "Calculating terms :")

    cinva = {}

    g = geom["g"]
    nabla = geom["nabla"]
    riem = g.riemann()
    riemu = riem.up(g)
    riemd = riem.down(g)
    riem2 = riemu["^ijkl"]*riemd["_ijkl"]
    if verbose==True:
        prog_bar.progress()

    riccu = geom["Ric"]
    riccd = riccu.down(g)
    ricc2 = riccu["^ij"]*riccd["_ij"]
    if verbose==True:
        prog_bar.progress()

    rics = geom["R"]
    drics = nabla(rics)
    ddrics = nabla(drics)
    boxrics = ddrics.up(g,0)["^k_k"]
    if verbose==True:
        prog_bar.progress()

    cinva["CC"] = riem2 - 2*ricc2 + rics**2/3
    cinva["CC"].set_name(latex_name=r"C^2["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["GB"] = riem2 - 4*ricc2 + rics**2
    cinva["GB"].set_name(latex_name=r"E["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["boxR"] = (2*boxrics)*1/2                      # The 2*1/2 multiplication is to make the object mutable. 
    cinva["boxR"].set_name(latex_name=r"\Box R["+g._latex_name+r"]")      # object must be mutable in order for the name to be changeable
    if verbose==True:
        prog_bar.progress()

    return cinva
