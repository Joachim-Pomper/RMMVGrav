"""Stress-energy tensors of the conformal anomaly on conformally flat spacetimes,
obtained by varying the Gauss-Bonnet and R^2 integrals."""

from sage.all import Integer


def aiset_cf_gb(geom, verbose=True):
    """ Stress-energy tensor, from varying the gb integral"""

    g      = geom["g"]
    ric_d  = geom["Ric"].down(g)
    ric_u  = geom["Ric"].up(g)
    ric_2  = ric_d["_kl"]*ric_u["^kl"]
    result = 2*ric_d.contract(1, ric_d.up(g,0), 0)          # 2 R_{ak} R^{k}_{b}
    result = result - Integer(4)/3 * geom["R"]*ric_d
    result = result + g*(Integer(1)/2 * geom["R"] * geom["R"] - ric_2)

    return result

def aiset_cf_r2(geom, cinva, verbose=True):
    """ Stress-energy tensor, from varying the rs_integral integral"""

    g      = geom["g"]
    result = geom["R"]*geom["Ric"].down(g) - geom["nabla"](geom["nabla"](geom["R"]))
    result = 4*result - g*(geom["R"]*geom["R"] - 4*cinva["boxR"])

    return result