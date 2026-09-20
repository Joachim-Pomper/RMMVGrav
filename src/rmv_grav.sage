#!/usr/bin/env sage -python

class DiscreteProgressBar():

    def __init__(self, total_steps, text="Progress: "):

        #stats
        self.total_steps = total_steps
        self.current_step    = 0
        self.percent = 0

        #visuals
        self.bar = None
        self.text = text

        self.update()

    def display(self):

        print(f"\r{self.bar}{self.percent}%", end="", flush=True)

        return
        
    def update(self):

        idx = self.current_step
        self.percent = round((idx / self.total_steps)*100.)
        self.bar =  self.text+"["+"#" * idx + "-" * (self.total_steps - idx)+"] "

        self.display()

        return
        
    def progress(self):

        self.current_step += 1
        self.update()

        return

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

    cinva["CC"] = riem2 - 2*ricc2 + rics^2/3
    cinva["CC"].set_name(latex_name=r"C^2["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["GB"] = riem2 - 4*ricc2 + rics^2
    cinva["GB"].set_name(latex_name=r"E["+g._latex_name+r"]")
    if verbose==True:
        prog_bar.progress()

    cinva["boxR"] = (2*boxrics)*1/2                      # The 2*1/2 multiplication is to make the object mutable. 
    cinva["boxR"].set_name(latex_name=r"\Box R["+g._latex_name+r"]")      # object must be mutable in order for the name to be changeable
    if verbose==True:
        prog_bar.progress()

    return cinva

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
    term3 = -2/3*rics*mv_f["boxf"]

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
    j3 = -2/3*rics*dphi

    # Result
    j_dil = j1 + j2 + j3
    j_dil.set_name(latex_name=r"J^\mathrm{Dil.}["+phi_str+"]")

    return j_dil

def calcATerms(geom, mv_phi, mv_psi, indices = list(range(1,21)), nameplates = "full"):
    """Calculates all the A-terms of the Mottola-Vaulin vacuum stress-energy tensor
    """
    #init a progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :")

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]         #\nabla_a
    ricc = geom["Ric"]            #R^{ab}
    rics = geom["R"]              #R
    g_str = g._latex_name

    # extract quantities from mv vacuum structs
    psi = mv_psi["f"]
    dpsi = mv_psi["df"]           #\nabla_a \psi
    ddpsi = mv_psi["ddf"]         #\nabla_b\nabla_a \psi
    dddpsi = mv_psi["dddf"]       #\nabla_c\nabla_b\nabla_a \psi
    boxpsi = mv_psi["boxf"]       #\square \psi 
    psi_str = psi._latex_name 
    
    phi = mv_phi["f"]
    dphi = mv_phi["df"]           #\nabla_a \varphi
    ddphi = mv_phi["ddf"]         #\nabla_b\nabla_a \varphi
    dddphi = mv_phi["dddf"]       #\nabla_c\nabla_b\nabla_a \varphi
    boxphi = mv_phi["boxf"]       #\square \varphi
    phi_str = phi._latex_name

    mixddphidpsi = dphi*dpsi                     # \nabla_a \varphi \nabla_b \psi
    contdphidpsi = dphi.up(g)["^k"]*dpsi["_k"]   # \nabla^a \varphi \nabla_a \psi
    
    # initiate dictionary
    aterms = {}
    arg_str = "["+g_str+", "+phi_str+", "+psi_str+"]"

    prog_bar.progress() # progress, because all precalculations are completed.

    #internal function for setting the name
    def setNameInternal(term, id, name):
        if nameplates == "full":
            disp_str = r"A%s:"%(id)
        else:
            name = r"\A^{(%s)}"%(id)+arg_str

        term.set_name(latex_name=name)

        prog_bar.progress()

    # A1 term
    if 1 in indices:
        term = dddpsi.up(g, 0)["^k_kl"]
        term = dphi*term
        term = -2*term.symmetrize()

        #set_name
        name = r"-2\left(\nabla_{(\mu}"+phi_str+r"\right)\left(\nabla_{\nu)}\square"+psi_str+r"\right)"
        setNameInternal(term, 1, name)

        aterms["A1"] = term

    # A2 term
    if 2 in indices:
        term = dddphi.up(g,0)["^k_kl"]
        term =term*dpsi
        term = -2*term.symmetrize()

        #set name 
        name = r"-2\left(\nabla_{(\mu}"+psi_str+r"\right)\left(\nabla_{\nu)}\square"+phi_str+r"\right)"
        setNameInternal(term, 2, name)

        aterms["A2"] = term

    # A3 term 
    if 3 in indices:
        term = 2*boxphi*ddpsi

        #set name 
        name =  r"2(\square "+phi_str+r")(\nabla_\mu\nabla_\nu"+psi_str+r")"
        setNameInternal(term, 3, name)

        aterms["A3"] = term

    # A4 term 
    if 4 in indices:
        term = 2*boxpsi*ddphi

        #set name 
        name =  r"2(\square "+psi_str+r")(\nabla_\mu\nabla_\nu"+phi_str+r")"
        setNameInternal(term, 4, name)

        aterms["A4"] = term

    # A5 term
    if 5 in indices:
        term = dphi.up(g)
        term = 2*term["^k"]*dddpsi["_jlk"]

        #set name 
        name =  r"2g^{\rho\sigma}(\nabla_\rho"+phi_str+r")(\nabla_\sigma\nabla_\mu\nabla_\nu"+psi_str+r")"
        setNameInternal(term, 5, name)

        aterms["A5"] = term

    # A6 term
    if 6 in indices:
        term = dpsi.up(g)
        term = 2*term["^k"]*dddphi["_jlk"]

        #set name 
        name =  r"2g^{\rho\sigma}(\nabla_\rho"+psi_str+r")(\nabla_\sigma\nabla_\mu\nabla_\nu"+phi_str+r")"
        setNameInternal(term, 6, name)

        aterms["A6"] = term

    # A7 term
    if 7 in indices:
        term = dphi.up(g)
        term = -4/3*term["^k"]*dddpsi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+phi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+psi_str+r"\right)"
        setNameInternal(term, 7, name)

        aterms["A7"] = term

    # A8 term
    if 8 in indices:
        term = dpsi.up(g)
        term = -4/3*term["^k"]*dddphi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+psi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+phi_str+r"\right)"
        setNameInternal(term, 8, name)

        aterms["A8"] = term

    # A9 term
    if 9 in indices:
        term = ricc.down(g)
        term = 4/3*term*contdphidpsi

        #set name
        name =  r"\frac{4}{3}R_{\mu\nu}[g^{\rho\sigma}\left(\nabla_\rho"+phi_str+r"\right)\left(\nabla_\sigma "+psi_str+r"\right)]"
        setNameInternal(term, 9, name)

        aterms["A9"] = term
    
    #A10 term
    if 10 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*mixddphidpsi["_jk"]
        term = -4*term.symmetrize()

        #set name
        name =  r"-4 R^\rho_{(\mu}\left(\nabla_{\nu)}"+phi_str+r"\right)\left(\nabla_{\rho}"+psi_str+r"\right)"
        setNameInternal(term, 10, name)

        aterms["A10"] = term

    #A11 term
    if 11 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*mixddphidpsi["_kj"]
        term = -4*term.symmetrize()

        #set name
        name =  r"-4 R^\rho_{(\mu}\left(\nabla_{\nu)}"+psi_str+r"\right)\left(\nabla_{\rho}"+phi_str+r"\right)"
        setNameInternal(term, 11, name)

        aterms["A11"] = term

    #A12 term
    if 12 in indices:
        term = mixddphidpsi.symmetrize()
        term = 4/3*rics*term    

        #set name

        name =  r"\frac{4}{3}R\left(\nabla_{(\mu}"+phi_str+r"\right)\left(\nabla_{\nu)}"+psi_str+r"\right)"
        setNameInternal(term, 12, name)

        aterms["A12"] = term

    #A13 term (proportional to g)
    if 13 in indices:
        term = -g*boxpsi*boxphi

        #set name
        name =  r"-g_{\mu\nu}\square"+phi_str+r"\square"+psi_str
        setNameInternal(term, 13, name)
        
        aterms["A13"] = term

    #A14 term (proportional to g)
    if 14 in indices:
        term = dpsi.up(g)
        term = term["^k"]*dddphi["_kjl"]
        term = term.up(g,0)["^k_k"]
        term = 1/3*g*term

        #set name
        name =  r"\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho"+phi_str+r"\right)\left(\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 14, name)
        
        aterms["A14"] = term

    #A15 term (proportional to g)
    if 15 in indices:
        term = dphi.up(g)
        term = term["^k"]*dddpsi["_kjl"]
        term = term.up(g,0)["^k_k"]
        term = 1/3*g*term

        #set name
        name =  r"\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho"+psi_str+r"\right)\left(\nabla_\sigma"+phi_str+r"\right)"
        setNameInternal(term, 15, name)
        
        aterms["A15"] = term

    #A16 term (proportional to g)
    if 16 in indices:
        term = ricc["^jk"]*mixddphidpsi["_jk"]
        term = 2*g*term

        #set name
        name =  r"2g_{\mu\nu}R^{\rho\sigma}\left(\nabla_{\rho}"+phi_str+r"\right)\left(\nabla_{\sigma}"+psi_str+r"\right)"
        setNameInternal(term, 16, name)
        
        aterms["A16"] = term

    #A17 term (proportional to g)
    if 17 in indices:
        term = -2/3*g*rics*contdphidpsi

        #set name
        name =  r"-\frac{2}{3} g_{\mu\nu} R \,g^{\rho\sigma}\left(\nabla_\rho "+phi_str+r"\right)\left(\nabla_\sigma "+psi_str+r"\right)"
        setNameInternal(term, 17, name)
        
        aterms["A17"] = term

    #A18 term 
    if 18 in indices:
        term = ddphi.up(g)["^kl"]*ddpsi["_kl"]
        term = 2/3*g*term

        #set name
        name =  r"\frac{2}{3}g_{\mu\nu}g^{\alpha\beta}g^{\rho\sigma}\left(\nabla_\alpha\nabla_\rho"+phi_str+r"\right)\left(\nabla_\beta\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 18, name)
        
        aterms["A18"] = term

    #A19 term 
    if 19 in indices:
        term = -4/3*ddphi.up(g,0)["^k_l"]*ddpsi["_kj"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\mu\nabla_\rho"+phi_str+r"\right)\left(\nabla_\nu\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 19, name)
        
        aterms["A19"] = term

        #A18 term 
    if 20 in indices:
        term = -4/3*ddpsi["_kj"]*ddphi.up(g,0)["^k_l"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\nu\nabla_\rho"+phi_str+r"\right)\left(\nabla_\mu\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 20, name)
        
        aterms["A20"] = term

    return aterms

def calcAtensor(geom, mv_phi, mv_psi):
    """Calculates the tensor A[g;phi,psi]
    """

    a_terms = calcATerms(geom, mv_phi, mv_psi, indices = list(range(1,21)))
    a_keys = list(a_terms.keys())
    a_tensor = a_terms[a_keys.pop()]

    prog_bar = DiscreteProgressBar(len(a_keys), "Summing terms :")
    for key in a_keys:
        a_tensor = a_tensor + a_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    psi_str = mv_psi["f"]._latex_name
    a_tensor.set_name(latex_name=r"A["+g_str+"; "+phi_str+", "+psi_str+"]")

    a_tensor.parts = a_terms

    return a_tensor


def calcBTerms(geom, mv_phi, indices = list(range(1,11)), nameplates = "full"):
    """Calculates all the B-terms of the Mottola-Vaulin vacuum stress-energy tensor
    """
    #set up progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :")

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]         #\nabla_a
    ricc = geom["Ric"]            #R^{ab}
    rics = geom["R"]              #R
    drics = nabla(rics)           #\nabla_a R
    weyl = geom["C"]              #C^{abcd}
    g_str = g._latex_name

    # extract quantities from mv vacuum structs
    dphi = mv_phi["df"]             # \nabla_a \varphi
    ddphi = mv_phi["ddf"]           # \nabla_b \nabla_a \varphi
    ddboxphi = mv_phi["ddboxf"]     # \nabla_b \nabla_a \square \varphi
    boxphi = mv_phi["boxf"]         # \square \varphi
    boxboxphi = mv_phi["boxboxf"]   # \square^2 \varphi

    phi_str = mv_phi["f"]._latex_name

    prog_bar.progress() # progress, because all precalculations are completed.

    # initiate dictionary
    bterms = {}
    arg_str = "["+g_str+", "+phi_str+"]"

    #define internal function to set name in order to avoid code repetition
    def setNameInternal(term, id, name):
        if nameplates == "full":
            disp_str = r"B%s:"%(id)
        else:
            name = r"\B^{(%s)}"%(id)+arg_str

        term.set_name(latex_name=name)

        prog_bar.progress()  

    #B1 term
    if 1 in indices:
        term = -2/3*ddboxphi

        #set_name
        name = r"-\frac{2}{3} \nabla_\mu\nabla_\nu \square "+phi_str
        setNameInternal(term, 1, name)

        bterms["B1"] = term

    #B2 term 
    if 2 in indices:
        term = weyl["^ijkl"]*ddphi["_lj"]
        term = -4*term.down(g)

        #set_name
        name = r"-4\,C_{\mu\;\;\nu}^{\;\;\rho\;\;\sigma}\nabla_\rho \nabla_\sigma"+phi_str
        setNameInternal(term, 2, name)

        bterms["B2"] = term

    #B3 term
    if 3 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*ddphi["_kj"]

        term = -4*term.symmetrize()

        #set_name
        name = r"-4\,R^\rho_{(\mu}\nabla_{\nu)}\nabla_\rho"+phi_str
        setNameInternal(term, 3, name)

        bterms["B3"] = term    

    #B4 term
    if 4 in indices:
        term = 8/3*ricc.down(g)*boxphi

        #set name
        name = r"\frac{8}{3} R_{\mu\nu}\square"+phi_str
        setNameInternal(term, 4, name)

        bterms["B4"] = term        

    #B5 term
    if 5 in indices:
        term = 4/3*rics*ddphi

        #set name
        name = r"\frac{4}{3} R \nabla_\mu\nabla_\nu"+phi_str
        setNameInternal(term, 5, name)
        
        bterms["B5"] = term  

    #B6 term
    if 6 in indices:
        term = drics*dphi
        term = -2/3*term.symmetrize()

        #set name 
        name = r"-\frac{2}{3} \left(\nabla_{(\mu} R\right)\left( \nabla_{\nu)}"+phi_str+r"\right)"
        setNameInternal(term, 6, name)

        bterms["B6"] = term  

    #B7 term
    if 7 in indices:
        term = 2/3*g*boxboxphi

        #set name 
        name = r"\frac{2}{3} g_{\mu\nu}\square^2 "+phi_str
        setNameInternal(term, 7, name)

        bterms["B7"] = term  

    #B8 term
    if 8 in indices:
        term = ricc["^kl"]*ddphi["_lk"]
        term = 2*g*term

        #set name 
        name = r"2 g_{\mu\nu} R^{\rho\sigma}\nabla_\rho\nabla_\sigma"+phi_str
        setNameInternal(term, 8, name)

        bterms["B8"] = term  

    #B9 term
    if 9 in indices:
        term = -4/3*g*rics*boxphi

        #set name 
        name = r"-\frac{4}{3} g_{\mu\nu}R\square"+phi_str
        setNameInternal(term, 9, name)

        bterms["B9"] = term  

    #B10 term
    if 10 in indices:
        term = drics.up(g)
        term = term["^k"]*dphi["_k"]
        term = 1/3*g*term

        #set name 
        name = r"\frac{1}{3}g_{\mu\nu}\, g^{\rho\sigma}\left(\nabla_\rho R\right)\nabla_\sigma"+phi_str
        setNameInternal(term, 10, name)

        bterms["B10"] = term  
    
    return bterms

def calcBtensor(geom, mv_phi):
    """Calculates the tensor B[g;phi]
    """

    b_terms = calcBTerms(geom, mv_phi, indices = list(range(1,11)))
    b_keys = list(b_terms.keys())
    b_tensor = b_terms[b_keys.pop()]

    prog_bar = DiscreteProgressBar(len(b_keys), "Summing terms :")
    for key in b_keys:
        b_tensor = b_tensor + b_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    b_tensor.set_name(latex_name=r"B["+g_str+"; "+phi_str+"]")

    b_tensor.parts = b_terms

    return b_tensor


def calcCTerms(geom, mv_phi, indices = list(range(1,6)), nameplates = "full"):
    """Calculates all the C-terms of the Mottola-Vaulin vacuum stress-energy tensor
    """
    #set up progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :")

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]         #\nabla_a
    ricc = geom["Ric"]            #R^{ab}
    rics = geom["R"]              #R
    weyl = geom["C"]              #C^{abcd}
    g_str = g._latex_name
    
    #calcualte geometric quantities
    schout = 1/2*(ricc.down(g)-1/6*g*rics)       #S_{ab} = S_{ba}
    dschout = nabla(schout)                      #S_{ab;c} = \nabla_c S_{ab}
    ddschout = nabla(dschout)                    #S_{ab;cd} = \nabla_d \nabla_c S_{ab}
    boxschout = ddschout.up(g,3)["_ijk^k"]       #\Box S_{ab}

    # extract quantities from mv vacuum structs
    phi = mv_phi["f"]           #phi
    dphi = mv_phi["df"]         #phi_{;a} = \nabla_a \phi
    ddphi = mv_phi["ddf"]       #phi_{;ab} = \nabla_b \nabla_a \phi
    phi_str = phi._latex_name

    # initiate dictionary
    cterms = {}
    arg_str = "["+g_str+", "+phi_str+"]"

    prog_bar.progress() # progress, because all precalculations are completed.

    #define internal function to set name in order to avoid code repetition
    def setNameInternal(term, id, name):
        if nameplates == "full":
            disp_str = r"C%s:"%(id)
        else:
            name = r"\C^{(%s)}"%(id)+arg_str

        term.set_name(latex_name=name)
        prog_bar.progress() 

    #C1 term
    if 1 in indices:
        term = ddschout.up(g,0)["_ijk^k"]
        term = term.symmetrize()
        term = 4*phi*term

        #set_name
        name = r"4\,"+phi_str+r"\,\nabla_\alpha \nabla_{(\mu}S_{\nu)}^\alpha "
        setNameInternal(term, 1, name)

        cterms["C1"] = term

    #C2 term
    if 2 in indices:
        term = -4*phi*boxschout

        #set_name
        name = r""
        setNameInternal(term, 2, name)

        cterms["C2"] = term

    #C3 term
    if 3 in indices:
        term = 2*dschout.antisymmetrize(0,2)
        term = term["_ijk"]*(dphi.up(g)["^i"])
        term = 8*term.symmetrize()

        #term = nabla(weyl)["^ijkl_j"]
        #term = term["^ijk"]*dphi["_k"]
        #term = term.down(g)
        #term = term.symmetrize()
        #term = -8*term

        #set_name
        name = r"8\left(S_{\alpha (\mu;\nu)} -S_{(\nu \mu);\alpha}\right) \nabla^\alpha"+phi_str
        setNameInternal(term, 3, name)

        cterms["C3"] = term

    #C4 term
    if 4 in indices:
        term = weyl["^ijkl"]*ddphi["_jl"]
        term = term.down(g)
        term = term.symmetrize()
        term = -4*term

        #set_name
        name = r"-4 C_{(\mu\;\;\nu)}^{\;\;\beta\;\;\alpha}\left(\nabla_\alpha \nabla_\beta"+phi_str+r"\right)"
        setNameInternal(term, 4, name)

        cterms["C4"] = term

    #C5 term
    if 5 in indices:
        term = ricc.down(g)
        term = weyl["^ijkl"]*term["_jl"]
        term = term.down(g)
        term = -2*term*phi

        #set_name
        name = r"-2 C_{\mu\;\,\nu}^{\;\,\rho\;\,\sigma} R_{\rho\sigma}" + phi_str
        setNameInternal(term, 5, name)

        cterms["C5"] = term

    return cterms

def calcCtensor(geom, mv_phi):
    """Calculates the tensor C[g;phi]
    """

    c_terms = calcCTerms(geom, mv_phi, indices = list(range(1,6)))
    c_keys = list(c_terms.keys())
    c_tensor = c_terms[c_keys.pop()]

    prog_bar = DiscreteProgressBar(len(c_keys), "Summing terms :")
    for key in c_keys:
        c_tensor = c_tensor + c_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    c_tensor.set_name(latex_name=r"C["+g_str+"; "+phi_str+"]")

    c_tensor.parts = c_terms

    return c_tensor








