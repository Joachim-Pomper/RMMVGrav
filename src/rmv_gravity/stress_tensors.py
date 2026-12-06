"""The A-, B- and C-tensors entering the Mottola-Vaulin vacuum stress-energy tensor.

Reference: E. Mottola, R. Vaulin, Phys. Rev. D 74, 064004 (2006).
"""

from sage.all import Integer

from .progress import DiscreteProgressBar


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
        term = -Integer(4)/3*term["^k"]*dddpsi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+phi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+psi_str+r"\right)"
        setNameInternal(term, 7, name)

        aterms["A7"] = term

    # A8 term
    if 8 in indices:
        term = dpsi.up(g)
        term = -Integer(4)/3*term["^k"]*dddphi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+psi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+phi_str+r"\right)"
        setNameInternal(term, 8, name)

        aterms["A8"] = term

    # A9 term
    if 9 in indices:
        term = ricc.down(g)
        term = Integer(4)/3*term*contdphidpsi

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
        term = Integer(4)/3*rics*term    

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
        term = Integer(1)/3*g*term

        #set name
        name =  r"\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho"+phi_str+r"\right)\left(\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 14, name)
        
        aterms["A14"] = term

    #A15 term (proportional to g)
    if 15 in indices:
        term = dphi.up(g)
        term = term["^k"]*dddpsi["_kjl"]
        term = term.up(g,0)["^k_k"]
        term = Integer(1)/3*g*term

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
        term = -Integer(2)/3*g*rics*contdphidpsi

        #set name
        name =  r"-\frac{2}{3} g_{\mu\nu} R \,g^{\rho\sigma}\left(\nabla_\rho "+phi_str+r"\right)\left(\nabla_\sigma "+psi_str+r"\right)"
        setNameInternal(term, 17, name)
        
        aterms["A17"] = term

    #A18 term 
    if 18 in indices:
        term = ddphi.up(g)["^kl"]*ddpsi["_kl"]
        term = Integer(2)/3*g*term

        #set name
        name =  r"\frac{2}{3}g_{\mu\nu}g^{\alpha\beta}g^{\rho\sigma}\left(\nabla_\alpha\nabla_\rho"+phi_str+r"\right)\left(\nabla_\beta\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 18, name)
        
        aterms["A18"] = term

    #A19 term 
    if 19 in indices:
        term = -Integer(4)/3*ddphi.up(g,0)["^k_l"]*ddpsi["_kj"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\mu\nabla_\rho"+phi_str+r"\right)\left(\nabla_\nu\nabla_\sigma"+psi_str+r"\right)"
        setNameInternal(term, 19, name)
        
        aterms["A19"] = term

        #A18 term 
    if 20 in indices:
        term = -Integer(4)/3*ddpsi["_kj"]*ddphi.up(g,0)["^k_l"]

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
        term = -Integer(2)/3*ddboxphi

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
        term = Integer(8)/3*ricc.down(g)*boxphi

        #set name
        name = r"\frac{8}{3} R_{\mu\nu}\square"+phi_str
        setNameInternal(term, 4, name)

        bterms["B4"] = term        

    #B5 term
    if 5 in indices:
        term = Integer(4)/3*rics*ddphi

        #set name
        name = r"\frac{4}{3} R \nabla_\mu\nabla_\nu"+phi_str
        setNameInternal(term, 5, name)
        
        bterms["B5"] = term  

    #B6 term
    if 6 in indices:
        term = drics*dphi
        term = -Integer(2)/3*term.symmetrize()

        #set name 
        name = r"-\frac{2}{3} \left(\nabla_{(\mu} R\right)\left( \nabla_{\nu)}"+phi_str+r"\right)"
        setNameInternal(term, 6, name)

        bterms["B6"] = term  

    #B7 term
    if 7 in indices:
        term = Integer(2)/3*g*boxboxphi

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
        term = -Integer(4)/3*g*rics*boxphi

        #set name 
        name = r"-\frac{4}{3} g_{\mu\nu}R\square"+phi_str
        setNameInternal(term, 9, name)

        bterms["B9"] = term  

    #B10 term
    if 10 in indices:
        term = drics.up(g)
        term = term["^k"]*dphi["_k"]
        term = Integer(1)/3*g*term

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
    schout = Integer(1)/2*(ricc.down(g)-Integer(1)/6*g*rics)       #S_{ab} = S_{ba}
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








