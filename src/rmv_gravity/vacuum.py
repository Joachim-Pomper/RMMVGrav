"""Derivatives of the auxiliary (conformalon) scalar fields, the Paneitz operator
and the dilatation current."""

from sage.all import Integer

from .progress import DiscreteProgressBar


def calculateMVstruct(geom, scalar_field, verbose=True):
    """Calculate derived quantities from the gr-vacuum structures and the conformalon field, defining the vacuum in the EFT of gravity.

    Calculates the following quantities:
        1) 1st covariant derivative of scalar field
        2) 2nd covariant derivative of scalar field
        3) 3rd covariant derivative of scalar field
        4) d'alambertian of scalar field
        5) 1st covariant derivative of d'alambertian of scalar field
        6) 2nd covariant derivative of d'alambertian of scalar field
        7) double d'alambertian of scalar field
    """

    if verbose==True:
        prog_bar = DiscreteProgressBar(7, "Calculating terms :")

    mv = {}
    mv["f"] = scalar_field.copy()                   
    mv["f"].set_name(latex_name=scalar_field._latex_name)

    mv["df"] = geom["nabla"](mv["f"])    
    if verbose==True:
        prog_bar.progress()

    mv["ddf"] = geom["nabla"](mv["df"])        
    if verbose==True:
        prog_bar.progress()

    mv["boxf"] = mv["ddf"].up(geom["g"], 0)['^k_k']  
    mv["boxf"].set_name(latex_name=r"\square"+scalar_field._latex_name)
    if verbose==True:
        prog_bar.progress()

    mv["dddf"] = geom["nabla"](mv["ddf"])  
    if verbose==True:
        prog_bar.progress() 

    mv["dboxf"] = geom["nabla"](mv["boxf"])  
    if verbose==True:
        prog_bar.progress()   

    mv["ddboxf"] = geom["nabla"](mv["dboxf"])
    if verbose==True:
        prog_bar.progress()

    mv["boxboxf"] = mv["ddboxf"].up(geom["g"], 0)['^k_k']     
    mv["boxboxf"].set_name(latex_name=r"\square^2"+scalar_field._latex_name)
    if verbose==True:
        prog_bar.progress()

    return mv

def paneitz4(geom, mv_f):
    r"""Calculate paneitz4 operator of a scalar field
    """

    # extract required quantities
    g = geom["g"]
    nabla = geom["nabla"]
    ricc = geom["Ric"]
    rics = geom["R"]
    
    df = mv_f["df"]
    ddf = mv_f["ddf"]

    # term 1
    term1 = mv_f["boxboxf"]
    
    # term 2
    term2 = 2*ricc["^kj"]*ddf["_kj"]
    
    # term 3
    term3 = -Integer(2)/3*rics*mv_f["boxf"]

    # term 4
    term4 = nabla(rics).up(g)
    term4 = term4["^k"]*df["_k"]/3

    d4phi = term1+term2+term3+term4
    d4phi.set_name(latex_name=R"\Delta^4 "+ mv_f["f"]._latex_name)
    
    return d4phi

def dilatationCurrent(geom, mv_phi):
    """Calculates the dilatation current, defined via  \\nabla^\\mu J_\\mu = pan4 \\phi.
    """

    # extract quantities from mv vacuum structs
    dphi    = mv_phi["df"]          #\nabla_a \phi
    ddphi   = mv_phi["ddf"]         #\nabla_b\nabla_a \phi
    dddphi  = mv_phi["dddf"]        #\nabla_c\nabla_b\nabla_a \phi
    boxphi  = mv_phi["boxf"]        #\square \phi
    dboxphi = mv_phi["dboxf"]       #\nabla_a box\phi
    phi_str = mv_phi["f"]._latex_name

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]           #\nabla_a
    ricc  = geom["Ric"]             #R^{ab}
    rics  = geom["R"]               #R
    g_str = g._latex_name

    # J1 term
    j1 = dboxphi

    # j2 term
    j2 = 2*ricc["^kl"]*dphi["_l"]
    j2 = j2.down(g)

    # J3 term
    j3 = -Integer(2)/3*rics*dphi

    # Result
    j_dil = j1 + j2 + j3
    j_dil.set_name(latex_name=r"J^\mathrm{Dil.}["+phi_str+"]")

    return j_dil
