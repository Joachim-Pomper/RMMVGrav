"""
SageMath implementation of the analytic solutions of the conformalon equation 
in a Schwarzschild background, as a function of a radial coordinate r and a radial 
scale r_s.
"""

from sage.all import log, polylog


def big_f_aux(r, r_s):

    return (
        polylog(2, r_s / r)
        - r * (r + 2 * r_s) / (2 * r_s**2) * log(r/r_s)
        + (r**2 + 2 * r_s * r - 3 * r_s**2)
        / (2 * r_s**2)
        * log(r / r_s - 1)
    )

def phi_ss_h(r, r_s):
    return log(1 - r_s / r)

def dphi_ss_h(r,r_s):
    return r_s/(r*(r-r_s))

def phi_ss_8(r, r_s):
    return (r + r_s)**2 /(2*r_s**2) + log(r/r_s)

def dphi_ss_8(r,r_s):
    return (r/r_s + 1 +r_s/r)/r_s

def dphi_ss_q(r,r_s):
    return 1/(3*r_s)*(r/r_s + 1 +r_s/r)*log(1-r_s/r) - r_s/(3*r*(r-r_s))*log(r/r_s) - (3*r_s+r)/(6*r*r_s)

def phi_ss_q(r, r_s):
    return (
        2 * phi_ss_h(r, r_s) / 3
        - phi_ss_8(r, r_s) * phi_ss_h(r, r_s) / 3
        - r / (3*r_s)
        + 2 * big_f_aux(r, r_s) / 3
    )

def dphi_ss_i(r,r_s):
    return -2/(3*r_s)*(r/r_s + 1 +r_s/r)*log(1-r_s/r) -(3*r_s+2*r)/(3*r*r_s)

def phi_ss_i(r, r_s):
    return (
        -log(r / r_s)
        - r / (3 * r_s)
        - 2 * big_f_aux(r, r_s) / 3 
    )

