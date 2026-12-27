import math
import os
import sys

# Allow running either from Lore_security/ or inside a lattice-estimator container.
here = os.path.dirname(os.path.abspath(__file__))
parent = os.path.dirname(here)
if parent not in sys.path:
    sys.path.insert(0, parent)
if os.path.isdir("/lattice-estimator") and "/lattice-estimator" not in sys.path:
    sys.path.append("/lattice-estimator")

from estimator import LWE, RC
from estimator.nd import NoiseDistribution
from sage.all import RR, factorial, log, oo, round, sqrt


class DiscreteDistribution(NoiseDistribution):
    """Discrete probability dictionary wrapper for the lattice estimator."""

    def __init__(self, dist: dict, n: int = None):
        total_prob = sum(dist.values())
        self.dist = {k: v / total_prob for k, v in dist.items()}
        mean = sum(val * prob for val, prob in self.dist.items())
        variance = sum(((val - mean) ** 2) * prob for val, prob in self.dist.items())
        super().__init__(
            n=n,
            mean=RR(mean),
            stddev=RR(sqrt(variance)),
            bounds=(min(self.dist.keys()), max(self.dist.keys())),
        )

    def resize(self, new_n):
        return DiscreteDistribution(dist=self.dist, n=new_n)

    def support_size(self, fraction=1.0):
        total_perms = factorial(self.n)
        denom = 1
        for prob in self.dist.values():
            denom *= factorial(int(round(prob * self.n)))
        return (total_perms / denom) * fraction

    def __call__(self, *args, **kwargs):
        return self.dist

    def __repr__(self):
        return f"DiscreteDist(mu={float(self.mean):.2f}, sigma={float(self.stddev):.3f})"


def rop_bits(cost) -> float:
    """Safely convert a Cost entry's rop to log2 float bits."""
    if cost is None:
        return math.inf
    rop = cost.get("rop")
    if rop is None or rop is oo:
        return math.inf
    try:
        bits = float(log(RR(rop), 2))
        return bits if math.isfinite(bits) else math.inf
    except Exception:
        return math.inf


# Marginal public-key rounding error laws under randomized even rounding:
# LORE-128:     {-1: 1/4, 0: 1/2, +1: 1/4}
# LORE-256..512: {-2: 1/32, -1: 1/4, 0: 7/16, +1: 1/4, +2: 1/32}
H_ROUNDING_ERROR = {-1: 1 / 4, 0: 1 / 2, 1: 1 / 4}
K_ROUNDING_ERROR = {-2: 1 / 32, -1: 1 / 4, 0: 7 / 16, 1: 1 / 4, 2: 1 / 32}

LORE_PARAMS = {
    "LORE-128": {
        "n_ring": 512,
        "k": 1,
        "t": 2,
        "s_counts": {-2: 1, -1: 50, 0: 410, 1: 50, 2: 1},
        "e_dist": H_ROUNDING_ERROR,
    },
    "LORE-256": {
        "n_ring": 512,
        "k": 2,
        "t": 2,
        "s_counts": {-2: 8, -1: 88, 0: 832, 1: 88, 2: 8},
        "e_dist": K_ROUNDING_ERROR,
    },
    "LORE-384": {
        "n_ring": 512,
        "k": 3,
        "t": 4,
        "s_counts": {-2: 38, -1: 169, 0: 1122, 1: 169, 2: 38},
        "e_dist": K_ROUNDING_ERROR,
    },
    "LORE-512": {
        "n_ring": 1024,
        "k": 2,
        "t": 2,
        "s_counts": {-2: 2, -1: 256, 0: 1532, 1: 256, 2: 2},
        "e_dist": K_ROUNDING_ERROR,
    },
}


def main():
    for name, cfg in LORE_PARAMS.items():
        dim = cfg["n_ring"] * cfg["k"]
        if sum(cfg["s_counts"].values()) != dim:
            raise ValueError(f"Secret count sum mismatch for {name}")
        q = 257 * cfg["t"]
        dist_s = DiscreteDistribution({v: c / dim for v, c in cfg["s_counts"].items()})
        dist_e = DiscreteDistribution(cfg["e_dist"])
        params = LWE.Parameters(n=dim, q=q, Xs=dist_s, Xe=dist_e, m=dim, tag=name)

        print(f"\n=== {name}: n={cfg['n_ring']}, k={cfg['k']}, t={cfg['t']}, Q={q} ===")
        for label, model in (("Classical (MATZOV)", RC.MATZOV), ("Quantum (ChaLoy21)", RC.ChaLoy21)):
            res = LWE.estimate(params, quiet=True, red_cost_model=model)
            best_att, best_bits = None, math.inf
            for att, cost in res.items():
                bits = rop_bits(cost)
                print(f"  [{label}] {att:16s}: {bits:7.2f} bits | {cost!r}")
                if bits < best_bits:
                    best_bits = bits
                    best_att = att
            print(f"  ==> {label} min: {best_bits:.2f} bits ({best_att})")


if __name__ == "__main__":
    main()
