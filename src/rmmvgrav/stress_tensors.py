# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""The A-, B-, C- and D-tensors entering the anomaly-induced stress-energy tensor.

References: E. Mottola, R. Vaulin, Phys. Rev. D 74, 064004 (2006) for the A-, B- and
C-tensors; E. Mottola, arXiv:2610.36735 (2026) for the D-tensor.
"""

from sage.all import Integer

from ._naming import named
from .progress import DiscreteProgressBar


def calcATerms(geom, mv_phi, mv_psi, indices = list(range(1,21)), nameplates = "full", verbose=True):
    r"""
    Compute the individual terms `A^{(i)}_{\mu\nu}[g;\varphi,\psi]`, `i = 1,\dots,20`,
    of the A-tensor.

    The terms are those of Mottola & Vaulin, Phys. Rev. D 74, 064004 (2006), Sec. III,
    rewritten with the product rule into 20 terms that are cheaper to evaluate. The
    explicit list, and how it follows from the paper, is given on the
    "How the code works" page of the documentation.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi``, ``mv_psi`` -- dictionaries returned by
      :func:`~rmmvgrav.vacuum.calculateMVstruct` for the two fields

    - ``indices`` -- list of integers (default: all terms); compute only these terms
    - ``nameplates`` -- string (default: ``"full"``); with ``"full"`` the LaTeX name
      of each term is its explicit formula, otherwise a short label such as
      `A^{(3)}[g, \varphi]`
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary ``{"A1": ..., "A20": ...}`` (only the requested keys) of rank-2
    covariant tensor fields.

    EXAMPLES::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcATerms
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: psi = M.scalar_field(function('w')(r), name='psi', latex_name=r'\psi')
        sage: mv_psi = calculateMVstruct(geom, psi, verbose=False)
        sage: terms = calcATerms(geom, mv_phi, mv_psi, indices=[3, 13], verbose=False)
        sage: sorted(terms)
        ['A13', 'A3']
        sage: latex(terms['A3'])
        2(\square \varphi)(\nabla_\mu\nabla_\nu\psi)
    """
    #init a progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :", enabled=verbose)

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
            name = r"A^{(%s)}"%(id)+arg_str

        term = named(term, name)

        prog_bar.progress()
        return term

    # A1 term
    if 1 in indices:
        term = dddpsi.up(g, 0)["^k_kl"]
        term = dphi*term
        term = -2*term.symmetrize()

        #set_name
        name = r"-2\left(\nabla_{(\mu}"+phi_str+r"\right)\left(\nabla_{\nu)}\square"+psi_str+r"\right)"
        term = setNameInternal(term, 1, name)

        aterms["A1"] = term

    # A2 term
    if 2 in indices:
        term = dddphi.up(g,0)["^k_kl"]
        term =term*dpsi
        term = -2*term.symmetrize()

        #set name 
        name = r"-2\left(\nabla_{(\mu}"+psi_str+r"\right)\left(\nabla_{\nu)}\square"+phi_str+r"\right)"
        term = setNameInternal(term, 2, name)

        aterms["A2"] = term

    # A3 term 
    if 3 in indices:
        term = 2*boxphi*ddpsi

        #set name 
        name =  r"2(\square "+phi_str+r")(\nabla_\mu\nabla_\nu"+psi_str+r")"
        term = setNameInternal(term, 3, name)

        aterms["A3"] = term

    # A4 term 
    if 4 in indices:
        term = 2*boxpsi*ddphi

        #set name 
        name =  r"2(\square "+psi_str+r")(\nabla_\mu\nabla_\nu"+phi_str+r")"
        term = setNameInternal(term, 4, name)

        aterms["A4"] = term

    # A5 term
    if 5 in indices:
        term = dphi.up(g)
        term = 2*term["^k"]*dddpsi["_jlk"]

        #set name 
        name =  r"2g^{\rho\sigma}(\nabla_\rho"+phi_str+r")(\nabla_\sigma\nabla_\mu\nabla_\nu"+psi_str+r")"
        term = setNameInternal(term, 5, name)

        aterms["A5"] = term

    # A6 term
    if 6 in indices:
        term = dpsi.up(g)
        term = 2*term["^k"]*dddphi["_jlk"]

        #set name 
        name =  r"2g^{\rho\sigma}(\nabla_\rho"+psi_str+r")(\nabla_\sigma\nabla_\mu\nabla_\nu"+phi_str+r")"
        term = setNameInternal(term, 6, name)

        aterms["A6"] = term

    # A7 term
    if 7 in indices:
        term = dphi.up(g)
        term = -Integer(4)/3*term["^k"]*dddpsi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+phi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+psi_str+r"\right)"
        term = setNameInternal(term, 7, name)

        aterms["A7"] = term

    # A8 term
    if 8 in indices:
        term = dpsi.up(g)
        term = -Integer(4)/3*term["^k"]*dddphi["_kjl"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\sigma "+psi_str+r"\right)\left(\nabla_\mu\nabla_\nu\nabla_\rho"+phi_str+r"\right)"
        term = setNameInternal(term, 8, name)

        aterms["A8"] = term

    # A9 term
    if 9 in indices:
        term = ricc.down(g)
        term = Integer(4)/3*term*contdphidpsi

        #set name
        name =  r"\frac{4}{3}R_{\mu\nu}[g^{\rho\sigma}\left(\nabla_\rho"+phi_str+r"\right)\left(\nabla_\sigma "+psi_str+r"\right)]"
        term = setNameInternal(term, 9, name)

        aterms["A9"] = term
    
    #A10 term
    if 10 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*mixddphidpsi["_jk"]
        term = -4*term.symmetrize()

        #set name
        name =  r"-4 R^\rho_{(\mu}\left(\nabla_{\nu)}"+phi_str+r"\right)\left(\nabla_{\rho}"+psi_str+r"\right)"
        term = setNameInternal(term, 10, name)

        aterms["A10"] = term

    #A11 term
    if 11 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*mixddphidpsi["_kj"]
        term = -4*term.symmetrize()

        #set name
        name =  r"-4 R^\rho_{(\mu}\left(\nabla_{\nu)}"+psi_str+r"\right)\left(\nabla_{\rho}"+phi_str+r"\right)"
        term = setNameInternal(term, 11, name)

        aterms["A11"] = term

    #A12 term
    if 12 in indices:
        term = mixddphidpsi.symmetrize()
        term = Integer(4)/3*rics*term    

        #set name

        name =  r"\frac{4}{3}R\left(\nabla_{(\mu}"+phi_str+r"\right)\left(\nabla_{\nu)}"+psi_str+r"\right)"
        term = setNameInternal(term, 12, name)

        aterms["A12"] = term

    #A13 term (proportional to g)
    if 13 in indices:
        term = -g*boxpsi*boxphi

        #set name
        name =  r"-g_{\mu\nu}\square"+phi_str+r"\square"+psi_str
        term = setNameInternal(term, 13, name)
        
        aterms["A13"] = term

    #A14 term (proportional to g)
    if 14 in indices:
        term = dpsi.up(g)
        term = term["^k"]*dddphi["_kjl"]
        term = term.up(g,0)["^k_k"]
        term = Integer(1)/3*g*term

        #set name
        name =  r"\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho"+phi_str+r"\right)\left(\nabla_\sigma"+psi_str+r"\right)"
        term = setNameInternal(term, 14, name)
        
        aterms["A14"] = term

    #A15 term (proportional to g)
    if 15 in indices:
        term = dphi.up(g)
        term = term["^k"]*dddpsi["_kjl"]
        term = term.up(g,0)["^k_k"]
        term = Integer(1)/3*g*term

        #set name
        name =  r"\frac{1}{3}g_{\mu\nu}g^{\rho\sigma}\left(\square\nabla_\rho"+psi_str+r"\right)\left(\nabla_\sigma"+phi_str+r"\right)"
        term = setNameInternal(term, 15, name)
        
        aterms["A15"] = term

    #A16 term (proportional to g)
    if 16 in indices:
        term = ricc["^jk"]*mixddphidpsi["_jk"]
        term = 2*g*term

        #set name
        name =  r"2g_{\mu\nu}R^{\rho\sigma}\left(\nabla_{\rho}"+phi_str+r"\right)\left(\nabla_{\sigma}"+psi_str+r"\right)"
        term = setNameInternal(term, 16, name)
        
        aterms["A16"] = term

    #A17 term (proportional to g)
    if 17 in indices:
        term = -Integer(2)/3*g*rics*contdphidpsi

        #set name
        name =  r"-\frac{2}{3} g_{\mu\nu} R \,g^{\rho\sigma}\left(\nabla_\rho "+phi_str+r"\right)\left(\nabla_\sigma "+psi_str+r"\right)"
        term = setNameInternal(term, 17, name)
        
        aterms["A17"] = term

    #A18 term 
    if 18 in indices:
        term = ddphi.up(g)["^kl"]*ddpsi["_kl"]
        term = Integer(2)/3*g*term

        #set name
        name =  r"\frac{2}{3}g_{\mu\nu}g^{\alpha\beta}g^{\rho\sigma}\left(\nabla_\alpha\nabla_\rho"+phi_str+r"\right)\left(\nabla_\beta\nabla_\sigma"+psi_str+r"\right)"
        term = setNameInternal(term, 18, name)
        
        aterms["A18"] = term

    #A19 term 
    if 19 in indices:
        term = -Integer(4)/3*ddphi.up(g,0)["^k_l"]*ddpsi["_kj"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\mu\nabla_\rho"+phi_str+r"\right)\left(\nabla_\nu\nabla_\sigma"+psi_str+r"\right)"
        term = setNameInternal(term, 19, name)
        
        aterms["A19"] = term

        #A18 term 
    if 20 in indices:
        term = -Integer(4)/3*ddpsi["_kj"]*ddphi.up(g,0)["^k_l"]

        #set name
        name =  r"-\frac{4}{3}g^{\rho\sigma}\left(\nabla_\nu\nabla_\rho"+phi_str+r"\right)\left(\nabla_\mu\nabla_\sigma"+psi_str+r"\right)"
        term = setNameInternal(term, 20, name)
        
        aterms["A20"] = term

    return aterms

def calcAtensor(geom, mv_phi, mv_psi, verbose=True):
    r"""
    Compute the tensor `A_{\mu\nu}[g;\varphi,\psi] = \sum_{i=1}^{20} A^{(i)}_{\mu\nu}`.

    It enters the anomaly-induced stress-energy tensor as
    `\tfrac{b'}{2}A_{\mu\nu}[g;\varphi,\varphi] + b\,A_{\mu\nu}[g;\varphi,\psi]`.
    It is traceless and satisfies
    `\nabla^\mu A_{\mu\nu}[g;\varphi,\psi] = -\Delta^4\psi\,\nabla_\nu\varphi - \Delta^4\varphi\,\nabla_\nu\psi`.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi``, ``mv_psi`` -- dictionaries returned by
      :func:`~rmmvgrav.vacuum.calculateMVstruct`; pass the same dictionary twice
      for `A[g;\varphi,\varphi]`
    - ``verbose`` -- boolean (default: ``True``); print progress bars

    OUTPUT:

    The rank-2 covariant tensor field `A_{\mu\nu}`. The individual terms are kept in
    its attribute ``.parts`` (the dictionary returned by :func:`calcATerms`).

    EXAMPLES::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcAtensor
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: psi = M.scalar_field(function('w')(r), name='psi', latex_name=r'\psi')
        sage: mv_psi = calculateMVstruct(geom, psi, verbose=False)
        sage: A = calcAtensor(geom, mv_phi, mv_psi, verbose=False)
        sage: A.tensor_type()
        (0, 2)
        sage: len(A.parts)
        20
        sage: A.up(g, 0).trace() == 0     # A is traceless
        True
    """

    a_terms = calcATerms(geom, mv_phi, mv_psi, indices = list(range(1,21)), verbose=verbose)
    a_keys = list(a_terms.keys())
    a_tensor = a_terms[a_keys.pop()]

    prog_bar = DiscreteProgressBar(len(a_keys), "Summing terms :", enabled=verbose)
    for key in a_keys:
        a_tensor = a_tensor + a_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    psi_str = mv_psi["f"]._latex_name
    a_tensor = named(a_tensor, r"A["+g_str+"; "+phi_str+", "+psi_str+"]")

    a_tensor.parts = a_terms

    return a_tensor


def calcBTerms(geom, mv_phi, indices = list(range(1,11)), nameplates = "full", verbose=True):
    r"""
    Compute the individual terms `B^{(i)}_{\mu\nu}[g;\varphi]`, `i = 1,\dots,10`,
    of the B-tensor (Mottola & Vaulin 2006, Sec. III).

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`

    - ``indices`` -- list of integers (default: all terms); compute only these terms
    - ``nameplates`` -- string (default: ``"full"``); with ``"full"`` the LaTeX name
      of each term is its explicit formula, otherwise a short label such as
      `B^{(3)}[g, \varphi]`
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary ``{"B1": ..., "B10": ...}`` (only the requested keys) of rank-2
    covariant tensor fields.

    EXAMPLES::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcBTerms
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: terms = calcBTerms(geom, mv_phi, indices=[4], nameplates="short", verbose=False)
        sage: list(terms)
        ['B4']
        sage: latex(terms['B4'])
        B^{(4)}[g, \varphi]
    """
    #set up progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :", enabled=verbose)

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
            name = r"B^{(%s)}"%(id)+arg_str

        term = named(term, name)

        prog_bar.progress()
        return term  

    #B1 term
    if 1 in indices:
        term = -Integer(2)/3*ddboxphi

        #set_name
        name = r"-\frac{2}{3} \nabla_\mu\nabla_\nu \square "+phi_str
        term = setNameInternal(term, 1, name)

        bterms["B1"] = term

    #B2 term 
    if 2 in indices:
        term = weyl["^ijkl"]*ddphi["_lj"]
        term = -4*term.down(g)

        #set_name
        name = r"-4\,C_{\mu\;\;\nu}^{\;\;\rho\;\;\sigma}\nabla_\rho \nabla_\sigma"+phi_str
        term = setNameInternal(term, 2, name)

        bterms["B2"] = term

    #B3 term
    if 3 in indices:
        term = ricc.down(g,0)
        term = term["^k_l"]*ddphi["_kj"]

        term = -4*term.symmetrize()

        #set_name
        name = r"-4\,R^\rho_{(\mu}\nabla_{\nu)}\nabla_\rho"+phi_str
        term = setNameInternal(term, 3, name)

        bterms["B3"] = term    

    #B4 term
    if 4 in indices:
        term = Integer(8)/3*ricc.down(g)*boxphi

        #set name
        name = r"\frac{8}{3} R_{\mu\nu}\square"+phi_str
        term = setNameInternal(term, 4, name)

        bterms["B4"] = term        

    #B5 term
    if 5 in indices:
        term = Integer(4)/3*rics*ddphi

        #set name
        name = r"\frac{4}{3} R \nabla_\mu\nabla_\nu"+phi_str
        term = setNameInternal(term, 5, name)
        
        bterms["B5"] = term  

    #B6 term
    if 6 in indices:
        term = drics*dphi
        term = -Integer(2)/3*term.symmetrize()

        #set name 
        name = r"-\frac{2}{3} \left(\nabla_{(\mu} R\right)\left( \nabla_{\nu)}"+phi_str+r"\right)"
        term = setNameInternal(term, 6, name)

        bterms["B6"] = term  

    #B7 term
    if 7 in indices:
        term = Integer(2)/3*g*boxboxphi

        #set name 
        name = r"\frac{2}{3} g_{\mu\nu}\square^2 "+phi_str
        term = setNameInternal(term, 7, name)

        bterms["B7"] = term  

    #B8 term
    if 8 in indices:
        term = ricc["^kl"]*ddphi["_lk"]
        term = 2*g*term

        #set name 
        name = r"2 g_{\mu\nu} R^{\rho\sigma}\nabla_\rho\nabla_\sigma"+phi_str
        term = setNameInternal(term, 8, name)

        bterms["B8"] = term  

    #B9 term
    if 9 in indices:
        term = -Integer(4)/3*g*rics*boxphi

        #set name 
        name = r"-\frac{4}{3} g_{\mu\nu}R\square"+phi_str
        term = setNameInternal(term, 9, name)

        bterms["B9"] = term  

    #B10 term
    if 10 in indices:
        term = drics.up(g)
        term = term["^k"]*dphi["_k"]
        term = Integer(1)/3*g*term

        #set name 
        name = r"\frac{1}{3}g_{\mu\nu}\, g^{\rho\sigma}\left(\nabla_\rho R\right)\nabla_\sigma"+phi_str
        term = setNameInternal(term, 10, name)

        bterms["B10"] = term  
    
    return bterms

def calcBtensor(geom, mv_phi, verbose=True):
    r"""
    Compute the tensor `B_{\mu\nu}[g;\varphi] = \sum_{i=1}^{10} B^{(i)}_{\mu\nu}`.

    It enters the anomaly-induced stress-energy tensor as
    `b'\,B_{\mu\nu}[g;\varphi] + b\,B_{\mu\nu}[g;\psi]`. Its trace is
    `B^\mu_{\;\mu} = 2\Delta^4\varphi` and its divergence is
    `\nabla^\mu B_{\mu\nu} = \tfrac{1}{2}(E - \tfrac{2}{3}\Box R)\nabla_\nu\varphi`.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`
    - ``verbose`` -- boolean (default: ``True``); print progress bars

    OUTPUT:

    The rank-2 covariant tensor field `B_{\mu\nu}`, with the individual terms in
    ``.parts``.

    EXAMPLES::

        sage: from rmmvgrav import (calculateGeometricStruct, calculateMVstruct,
        ....:                          calcBtensor, paneitz4)
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: B = calcBtensor(geom, mv_phi, verbose=False)
        sage: B.up(g, 0).trace() == 2*paneitz4(geom, mv_phi)
        True
    """

    b_terms = calcBTerms(geom, mv_phi, indices = list(range(1,11)), verbose=verbose)
    b_keys = list(b_terms.keys())
    b_tensor = b_terms[b_keys.pop()]

    prog_bar = DiscreteProgressBar(len(b_keys), "Summing terms :", enabled=verbose)
    for key in b_keys:
        b_tensor = b_tensor + b_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    b_tensor = named(b_tensor, r"B["+g_str+"; "+phi_str+"]")

    b_tensor.parts = b_terms

    return b_tensor


def calcCTerms(geom, mv_phi, indices = list(range(1,6)), nameplates = "full", verbose=True):
    r"""
    Compute the individual terms `C^{(i)}_{\mu\nu}[g;\varphi]`, `i = 1,\dots,5`, of the
    C-tensor.

    The two terms of Mottola & Vaulin (2006), eq. (3.37), are rewritten in terms of
    the Schouten tensor `S_{\mu\nu} = \tfrac{1}{2}(R_{\mu\nu} - \tfrac{1}{6}g_{\mu\nu}R)`
    to avoid differentiating the Weyl tensor; see the "How the code works" page of
    the documentation.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`

    - ``indices`` -- list of integers (default: all terms); compute only these terms
    - ``nameplates`` -- string (default: ``"full"``); with ``"full"`` the LaTeX name
      of each term is its explicit formula, otherwise a short label such as
      `C^{(3)}[g, \varphi]`
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary ``{"C1": ..., "C5": ...}`` (only the requested keys) of rank-2
    covariant tensor fields.

    EXAMPLES:

    The Weyl tensor vanishes in conformally flat spacetimes, and with it `C^{(4)}`::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcCTerms
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,x,y,z> = M.chart()
        sage: a = function('a')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1], g[2,2], g[3,3] = -a(t)^2, a(t)^2, a(t)^2, a(t)^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(t), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: calcCTerms(geom, mv_phi, indices=[4], verbose=False)['C4'] == 0
        True
    """
    #set up progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :", enabled=verbose)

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
            name = r"C^{(%s)}"%(id)+arg_str

        term = named(term, name)
        prog_bar.progress()
        return term

    #C1 term
    if 1 in indices:
        term = ddschout.up(g,0)["_ijk^k"]
        term = term.symmetrize()
        term = 4*phi*term

        #set_name
        name = r"4\,"+phi_str+r"\,\nabla_\alpha \nabla_{(\mu}S_{\nu)}^\alpha "
        term = setNameInternal(term, 1, name)

        cterms["C1"] = term

    #C2 term
    if 2 in indices:
        term = -4*phi*boxschout

        #set_name
        name = r"-4\,"+phi_str+r"\,\Box S_{\mu\nu}"
        term = setNameInternal(term, 2, name)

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
        term = setNameInternal(term, 3, name)

        cterms["C3"] = term

    #C4 term
    if 4 in indices:
        term = weyl["^ijkl"]*ddphi["_jl"]
        term = term.down(g)
        term = term.symmetrize()
        term = -4*term

        #set_name
        name = r"-4 C_{(\mu\;\;\nu)}^{\;\;\beta\;\;\alpha}\left(\nabla_\alpha \nabla_\beta"+phi_str+r"\right)"
        term = setNameInternal(term, 4, name)

        cterms["C4"] = term

    #C5 term
    if 5 in indices:
        term = ricc.down(g)
        term = weyl["^ijkl"]*term["_jl"]
        term = term.down(g)
        term = -2*term*phi

        #set_name
        name = r"-2 C_{\mu\;\,\nu}^{\;\,\rho\;\,\sigma} R_{\rho\sigma}" + phi_str
        term = setNameInternal(term, 5, name)

        cterms["C5"] = term

    return cterms

def calcCtensor(geom, mv_phi, verbose=True):
    r"""
    Compute the tensor `C_{\mu\nu}[g;\varphi] = \sum_{i=1}^{5} C^{(i)}_{\mu\nu}`.

    It enters the anomaly-induced stress-energy tensor as `b\,C_{\mu\nu}[g;\varphi]`.
    It is traceless and satisfies
    `\nabla^\mu C_{\mu\nu} = \tfrac{1}{2}C^2\,\nabla_\nu\varphi`.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`
    - ``verbose`` -- boolean (default: ``True``); print progress bars

    OUTPUT:

    The rank-2 covariant tensor field `C_{\mu\nu}`, with the individual terms in
    ``.parts``.

    EXAMPLES::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcCtensor
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: C = calcCtensor(geom, mv_phi, verbose=False)
        sage: C.up(g, 0).trace() == 0     # C is traceless
        True
    """

    c_terms = calcCTerms(geom, mv_phi, indices = list(range(1,6)), verbose=verbose)
    c_keys = list(c_terms.keys())
    c_tensor = c_terms[c_keys.pop()]

    prog_bar = DiscreteProgressBar(len(c_keys), "Summing terms :", enabled=verbose)
    for key in c_keys:
        c_tensor = c_tensor + c_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    c_tensor = named(c_tensor, r"C["+g_str+"; "+phi_str+"]")

    c_tensor.parts = c_terms

    return c_tensor


def calcDTerms(geom, mv_phi, indices = list(range(1,19)), nameplates = "full", verbose=True):
    r"""
    Compute the individual terms `D^{(i)}_{\mu\nu}[g;\varphi]`, `i = 1,\dots,18`,
    of the D-tensor (Mottola, arXiv:2610.36735, eq. (99)).

    Terms 1-5 are linear in `\varphi`, terms 6-13 quadratic, terms 14-16 cubic and
    terms 17-18 quartic. Term 17 differs from the printed eq. (99), which appears to
    contain a typo there; see the "How the code works" page of the documentation.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`

    - ``indices`` -- list of integers (default: all terms); compute only these terms
    - ``nameplates`` -- string (default: ``"full"``); with ``"full"`` the LaTeX name
      of each term is its explicit formula, otherwise a short label such as
      `D^{(3)}[g, \varphi]`
    - ``verbose`` -- boolean (default: ``True``); print a progress bar

    OUTPUT:

    A dictionary ``{"D1": ..., "D18": ...}`` (only the requested keys) of rank-2
    covariant tensor fields.

    EXAMPLES::

        sage: from rmmvgrav import calculateGeometricStruct, calculateMVstruct, calcDTerms
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: terms = calcDTerms(geom, mv_phi, indices=[10, 14], verbose=False)
        sage: sorted(terms)
        ['D10', 'D14']
        sage: latex(terms['D10'])
        -\frac{1}{2}g_{\mu\nu}(\square \varphi)^2
    """
    #set up progress bar
    prog_bar = DiscreteProgressBar(len(indices)+1, "Calculating terms :", enabled=verbose)

    # extract quantities from geometry
    g = geom["g"]
    nabla = geom["nabla"]         #\nabla_a
    ricc = geom["Ric"]            #R^{ab}
    rics = geom["R"]              #R
    drics = nabla(rics)           #\nabla_a R
    g_str = g._latex_name

    # extract quantities from mv vacuum structs
    dphi = mv_phi["df"]             # \nabla_a \varphi
    boxphi = mv_phi["boxf"]         # \square \varphi
    dboxphi = mv_phi["dboxf"]       # \nabla_a \square \varphi
    ddboxphi = mv_phi["ddboxf"]     # \nabla_b \nabla_a \square \varphi
    boxboxphi = mv_phi["boxboxf"]   # \square^2 \varphi
    phi_str = mv_phi["f"]._latex_name

    # derived quantities
    grad2 = dphi.up(g)["^k"]*dphi["_k"]       # (\nabla\varphi)^2
    dgrad2 = nabla(grad2)                     # \nabla_a (\nabla\varphi)^2
    ddgrad2 = nabla(dgrad2)                   # \nabla_b \nabla_a (\nabla\varphi)^2
    boxgrad2 = ddgrad2.up(g,0)["^k_k"]        # \square (\nabla\varphi)^2

    prog_bar.progress() # progress, because all precalculations are completed.

    # initiate dictionary
    dterms = {}
    arg_str = "["+g_str+", "+phi_str+"]"

    #define internal function to set name in order to avoid code repetition
    def setNameInternal(term, id, name):
        if nameplates == "full":
            disp_str = r"D%s:"%(id)
        else:
            name = r"D^{(%s)}"%(id)+arg_str

        term.set_name(latex_name=name)
        prog_bar.progress()

    #D1 term
    if 1 in indices:
        term = Integer(2)/3*ddboxphi

        #set_name
        name = r"\frac{2}{3}\nabla_\mu\nabla_\nu\square "+phi_str
        setNameInternal(term, 1, name)

        dterms["D1"] = term

    #D2 term
    if 2 in indices:
        term = -Integer(2)/3*g*boxboxphi

        #set_name
        name = r"-\frac{2}{3}g_{\mu\nu}\square^2 "+phi_str
        setNameInternal(term, 2, name)

        dterms["D2"] = term

    #D3 term
    if 3 in indices:
        term = -Integer(2)/3*ricc.down(g)*boxphi

        #set_name
        name = r"-\frac{2}{3}R_{\mu\nu}\square "+phi_str
        setNameInternal(term, 3, name)

        dterms["D3"] = term

    #D4 term
    if 4 in indices:
        term = Integer(2)/3*(drics*dphi).symmetrize()

        #set_name
        name = r"\frac{2}{3}\left(\nabla_{(\mu}R\right)\left(\nabla_{\nu)}"+phi_str+r"\right)"
        setNameInternal(term, 4, name)

        dterms["D4"] = term

    #D5 term
    if 5 in indices:
        term = -Integer(1)/3*g*(drics.up(g)["^k"]*dphi["_k"])

        #set_name
        name = r"-\frac{1}{3}g_{\mu\nu}\left(\nabla^\rho R\right)\nabla_\rho "+phi_str
        setNameInternal(term, 5, name)

        dterms["D5"] = term

    #D6 term
    if 6 in indices:
        term = 2*(dboxphi*dphi).symmetrize()

        #set_name
        name = r"2\left(\nabla_{(\mu}\square "+phi_str+r"\right)\left(\nabla_{\nu)}"+phi_str+r"\right)"
        setNameInternal(term, 6, name)

        dterms["D6"] = term

    #D7 term
    if 7 in indices:
        term = -Integer(1)/3*ddgrad2

        #set_name
        name = r"-\frac{1}{3}\nabla_\mu\nabla_\nu(\nabla "+phi_str+r")^2"
        setNameInternal(term, 7, name)

        dterms["D7"] = term

    #D8 term
    if 8 in indices:
        term = Integer(1)/3*ricc.down(g)*grad2

        #set_name
        name = r"\frac{1}{3}R_{\mu\nu}(\nabla "+phi_str+r")^2"
        setNameInternal(term, 8, name)

        dterms["D8"] = term

    #D9 term
    if 9 in indices:
        term = Integer(1)/3*rics*(dphi*dphi)

        #set_name
        name = r"\frac{1}{3}R\,\nabla_\mu "+phi_str+r"\nabla_\nu "+phi_str
        setNameInternal(term, 9, name)

        dterms["D9"] = term

    #D10 term
    if 10 in indices:
        term = -Integer(1)/2*g*boxphi**2

        #set_name
        name = r"-\frac{1}{2}g_{\mu\nu}(\square "+phi_str+r")^2"
        setNameInternal(term, 10, name)

        dterms["D10"] = term

    #D11 term
    if 11 in indices:
        term = -g*(dboxphi.up(g)["^k"]*dphi["_k"])

        #set_name
        name = r"-g_{\mu\nu}\left(\nabla^\rho\square "+phi_str+r"\right)\nabla_\rho "+phi_str
        setNameInternal(term, 11, name)

        dterms["D11"] = term

    #D12 term
    if 12 in indices:
        term = Integer(1)/3*g*boxgrad2

        #set_name
        name = r"\frac{1}{3}g_{\mu\nu}\square(\nabla "+phi_str+r")^2"
        setNameInternal(term, 12, name)

        dterms["D12"] = term

    #D13 term
    if 13 in indices:
        term = -Integer(1)/6*g*rics*grad2

        #set_name
        name = r"-\frac{1}{6}g_{\mu\nu}R(\nabla "+phi_str+r")^2"
        setNameInternal(term, 13, name)

        dterms["D13"] = term

    #D14 term
    if 14 in indices:
        term = boxphi*(dphi*dphi)

        #set_name
        name = r"\square "+phi_str+r"\,\nabla_\mu "+phi_str+r"\nabla_\nu "+phi_str
        setNameInternal(term, 14, name)

        dterms["D14"] = term

    #D15 term
    if 15 in indices:
        term = -(dgrad2*dphi).symmetrize()

        #set_name
        name = r"-\left(\nabla_{(\mu}(\nabla "+phi_str+r")^2\right)\nabla_{\nu)}"+phi_str
        setNameInternal(term, 15, name)

        dterms["D15"] = term

    #D16 term
    if 16 in indices:
        term = Integer(1)/2*g*(dgrad2.up(g)["^k"]*dphi["_k"])

        #set_name
        name = r"\frac{1}{2}g_{\mu\nu}\left(\nabla^\rho(\nabla "+phi_str+r")^2\right)\nabla_\rho "+phi_str
        setNameInternal(term, 16, name)

        dterms["D16"] = term

    #D17 term
    if 17 in indices:
        term = -Integer(1)/2*grad2*(dphi*dphi)

        #set_name
        name = r"-\frac{1}{2}(\nabla "+phi_str+r")^2\nabla_\mu "+phi_str+r"\nabla_\nu "+phi_str
        setNameInternal(term, 17, name)

        dterms["D17"] = term

    #D18 term
    if 18 in indices:
        term = Integer(1)/8*g*grad2**2

        #set_name
        name = r"\frac{1}{8}g_{\mu\nu}\left((\nabla "+phi_str+r")^2\right)^2"
        setNameInternal(term, 18, name)

        dterms["D18"] = term

    return dterms

def calcDtensor(geom, mv_phi, verbose=True):
    r"""
    Compute the tensor `D_{\mu\nu}[g;\varphi] = \sum_{i=1}^{18} D^{(i)}_{\mu\nu}`.

    It is the metric variation

    .. MATH::

        D_{\mu\nu} = -\frac{2}{\sqrt{-g}}\frac{\delta S_D}{\delta g^{\mu\nu}}, \qquad
        S_D = \frac{1}{2}\int d^4x\,\sqrt{-g}\,\Big\{\tfrac{2}{3}R\,\Box\varphi
        + (\Box\varphi)^2 - \tfrac{1}{3}R\,(\nabla\varphi)^2
        - \Box\varphi\,(\nabla\varphi)^2 + \tfrac{1}{4}\big[(\nabla\varphi)^2\big]^2\Big\},

    of the part of the Wess-Zumino action that an independent `c\,\Box R` term in the
    trace anomaly adds (Mottola, arXiv:2610.36735, eqs. (86) and (99)). It enters the
    anomaly-induced stress-energy tensor of the one-field theory as
    `\left(b' + \tfrac{3}{2}c\right)D_{\mu\nu}[g;\varphi]`.

    Unlike `A` and `C` it is not traceless. With

    .. MATH::

        K_\mu = \tfrac{2}{3}R\,\nabla_\mu\varphi + 2\nabla_\mu\Box\varphi
        - \nabla_\mu(\nabla\varphi)^2 + 2\,\Box\varphi\,\nabla_\mu\varphi
        - (\nabla\varphi)^2\,\nabla_\mu\varphi ,

    (see :func:`~rmmvgrav.vacuum.currentK`), it satisfies `D^\mu_{\;\mu} = -\nabla^\mu K_\mu` and
    `\nabla^\mu D_{\mu\nu} = \left(\tfrac{1}{3}\Box R - \tfrac{1}{2}D^\lambda_{\;\lambda}\right)\nabla_\nu\varphi`.

    INPUT:

    - ``geom`` -- dictionary returned by
      :func:`~rmmvgrav.geometry.calculateGeometricStruct`
    - ``mv_phi`` -- dictionary returned by :func:`~rmmvgrav.vacuum.calculateMVstruct`
    - ``verbose`` -- boolean (default: ``True``); print progress bars

    OUTPUT:

    The rank-2 covariant tensor field `D_{\mu\nu}`, with the individual terms in
    ``.parts``.

    EXAMPLES:

    Check `D^\mu_{\;\mu} = -\nabla^\mu K_\mu` for a static field on Schwarzschild,
    where `R = 0`::

        sage: from rmmvgrav import (calculateGeometricStruct, calculateMVstruct,
        ....:                          calcDtensor, currentK)
        sage: M = Manifold(4, 'M', structure='Lorentzian')
        sage: X.<t,r,th,ph> = M.chart(r't r:(0,+oo) th:(0,pi):\theta ph:(0,2*pi):\phi')
        sage: m = var('m')
        sage: g = M.metric('g')
        sage: g[0,0], g[1,1] = -(1 - 2*m/r), 1/(1 - 2*m/r)
        sage: g[2,2], g[3,3] = r^2, (r*sin(th))^2
        sage: geom = calculateGeometricStruct(g, verbose=False)
        sage: phi = M.scalar_field(function('u')(r), name='phi', latex_name=r'\varphi')
        sage: mv_phi = calculateMVstruct(geom, phi, verbose=False)
        sage: D = calcDtensor(geom, mv_phi, verbose=False)
        sage: len(D.parts)
        18
        sage: K = currentK(geom, mv_phi)
        sage: D.up(g, 0).trace() == -geom['nabla'](K.up(g)).trace()
        True
    """

    d_terms = calcDTerms(geom, mv_phi, indices = list(range(1,19)), verbose=verbose)
    d_keys = list(d_terms.keys())
    d_tensor = d_terms[d_keys.pop()]

    prog_bar = DiscreteProgressBar(len(d_keys), "Summing terms :", enabled=verbose)
    for key in d_keys:
        d_tensor = d_tensor + d_terms[key]
        prog_bar.progress()

    #set name
    g_str = geom["g"]._latex_name
    phi_str = mv_phi["f"]._latex_name
    d_tensor.set_name(latex_name=r"D["+g_str+"; "+phi_str+"]")

    d_tensor.parts = d_terms

    return d_tensor





