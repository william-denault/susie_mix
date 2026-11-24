import json
from pathlib import Path
import numpy as np

rng = np.random.default_rng(20261119)
worst_bf_error = 0.0
for _ in range(100):
    z, r = rng.normal(size=(2, 12))
    V, sigma2 = np.exp(rng.normal(size=2))
    S, T = z @ z, z @ r
    v = V * sigma2 / (sigma2 + V * S)
    m = V * T / (sigma2 + V * S)
    logbf = -0.5 * np.log1p(V * S / sigma2) + m * m / (2 * v)
    covariance = sigma2 * np.eye(12) + V * np.outer(z, z)
    direct = -0.5 * (np.linalg.slogdet(covariance)[1] - 12 * np.log(sigma2))
    direct -= 0.5 * (r @ np.linalg.solve(covariance, r) - r @ r / sigma2)
    worst_bf_error = max(worst_bf_error, abs(logbf - direct))
    assert abs(logbf - direct) < 1e-10
    assert np.isclose(v, 1 / (1 / V + S / sigma2))

    a = rng.dirichlet(np.ones(5))
    w = rng.dirichlet(np.ones(17))
    bf = np.exp(rng.normal(size=(5, 17)))
    snp_bf = bf @ w
    evidence = a @ snp_bf
    alpha = a * snp_bf / evidence
    omega = w[None, :] * bf / snp_bf[:, None]
    rho = a[:, None] * w[None, :] * bf / evidence
    assert np.isclose(rho.sum(), 1)
    assert np.allclose(rho, alpha[:, None] * omega)
    assert np.allclose(rho.sum(axis=1), alpha)

    # A forced-additive SNP stays in inference but outside learning counts.
    # Do not scale up the remaining free assignment mass to one per row.
    w_eff = np.broadcast_to(w, (5, 17)).copy()
    w_eff[0] = 0
    w_eff[0, 8] = 1
    joint = a[:, None] * w_eff * bf
    joint /= joint.sum()
    counts = joint[1:].sum(axis=0)
    w_new = counts / counts.sum()
    gain = counts @ (np.log(w_new) - np.log(w))
    assert gain >= -1e-12
    assert np.isclose(counts.sum(), 1 - joint[0].sum())

    info = rng.dirichlet(np.ones(17))
    U, I = 9.0, 1.0
    updated = (U * w + I * info) / (U + I)
    assert np.allclose(updated - w, 0.1 * (info - w))

result = {'cases': 100, 'maximum_log_bayes_factor_error': worst_bf_error,
          'posterior_normalization': 'passed',
          'collapsed_EM_expected_objective_gain': 'passed',
          'weak_information_update_identity': 'passed'}
Path(__file__).with_name('math_checks.json').write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
