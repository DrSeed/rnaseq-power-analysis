# Simulation-based power for two-group RNA-seq comparisons with a negative binomial LRT.
import math
import numpy as np


def _nb_loglik(y, mu, r):
    # NB log-likelihood up to terms that cancel in a likelihood-ratio test.
    mu = np.maximum(mu, 1e-12)
    return np.sum(np.where(y > 0, y * np.log(mu), 0.0) - (y + r) * np.log(mu + r), axis=-1)


def nb_lrt_pvalues(y1, y2, dispersion):
    """Likelihood-ratio test of equal means, dispersion treated as known. Arrays: (n_sim, n)."""
    r = 1.0 / dispersion
    mu1, mu2 = y1.mean(axis=1, keepdims=True), y2.mean(axis=1, keepdims=True)
    mu0 = np.concatenate([y1, y2], axis=1).mean(axis=1, keepdims=True)
    full = _nb_loglik(y1, mu1, r) + _nb_loglik(y2, mu2, r)
    null = _nb_loglik(y1, mu0, r) + _nb_loglik(y2, mu0, r)
    stat = np.clip(2 * (full - null), 0, None)
    return np.array([math.erfc(math.sqrt(s / 2)) for s in stat])


def simulate_power(mean_count, fold_change, n_per_group, dispersion=0.1,
                   alpha=0.05, n_sim=2000, seed=0):
    rng = np.random.default_rng(seed)
    r = 1.0 / dispersion

    def draw(mu):
        return rng.negative_binomial(r, r / (r + mu), size=(n_sim, n_per_group))

    p = nb_lrt_pvalues(draw(mean_count), draw(mean_count * fold_change), dispersion)
    return float(np.mean(p < alpha))


def replicates_needed(mean_count, fold_change, dispersion=0.1, alpha=0.05, target=0.8, max_n=40):
    for n in range(2, max_n + 1):
        if simulate_power(mean_count, fold_change, n, dispersion, alpha, n_sim=1000) >= target:
            return n
    return None
