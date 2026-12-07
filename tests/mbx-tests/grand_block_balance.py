"""Enumerate grand-canonical CBMC proposals and the outer MBX block correction.

Four equivalent-volume lattice sites admit at most one molecule each. Energies
are in kBT units. The CB bias is deliberately different from the surrogate.
Insertion grows two trial sites. Deletion retraces the chosen molecule plus one
random trial. Reinsertion uses independent grow/retrace trial sets. The four
inner move families have the manuscript's respective weights 1, 1, 1, 4.
This is an algebraic test, independent of the native RASPA/MBX integration.
"""
from itertools import product
from math import exp

SITES = range(4)
STATES = range(1 << len(SITES))
ACTIVITY = 0.8
BIAS = [1.8, 0.65, 1.1, 1.45]


def occupied(state):
    return [i for i in SITES if state & (1 << i)]


def surrogate(state):
    return sum((0.1, -0.2, 0.45, -0.3)[i] for i in occupied(state)) + 0.4 * bool(state & 1 and state & 2)


def induction(state):
    n = state.bit_count()
    return -0.3 * n - 0.7 * bool(state & 2 and state & 8) + 0.45 * bool(state & 1 and state & 4)


def weight(base, site):
    return 0.0 if base & (1 << site) else BIAS[site]


def grows(base):
    """Ordered draws with replacement, including repeated sites and failed growth."""
    for trials in product(SITES, repeat=2):
        weights = [weight(base, site) for site in trials]
        total = sum(weights)
        if total:
            for site, w in zip(trials, weights):
                if w:
                    yield site, total, w / (len(SITES) ** 2 * total)


def inner():
    p = [[0.0 for _ in STATES] for _ in STATES]
    for a in STATES:
        n = a.bit_count()
        sites = occupied(a)

        def transition(b, proposal, ratio):
            if b != a:
                p[a][b] += proposal * min(1.0, ratio)

        # Symmetric displacement and rotation analogues on the periodic lattice.
        for i in sites:
            for j, probability in [((i-1) % 4, 0.5), ((i+1) % 4, 0.5), (i ^ 1, 1.0)]:
                if not a & (1 << j):
                    b = a ^ (1 << i) ^ (1 << j)
                    transition(b, probability / (7 * n), exp(surrogate(a) - surrogate(b)))

            base = a ^ (1 << i)
            for auxiliary in SITES:
                retrace = BIAS[i] + weight(base, auxiliary)
                reverse_growth = ACTIVITY * len(SITES) * (retrace / 2) / (n * BIAS[i])
                ratio = exp(surrogate(a) - surrogate(base)) / reverse_growth
                transition(base, 2 / (7 * n * len(SITES)), ratio)
                for j, growth, prob in grows(base):
                    b = base | (1 << j)
                    ratio = growth * BIAS[i] * exp(surrogate(a) - surrogate(b)) / (retrace * BIAS[j])
                    transition(b, prob / (7 * n * len(SITES)), ratio)

        for j, growth, prob in grows(a):
            b = a | (1 << j)
            ratio = ACTIVITY * len(SITES) * (growth / 2) / ((n + 1) * BIAS[j])
            transition(b, (2 / 7) * prob, ratio * exp(surrogate(a) - surrogate(b)))
        p[a][a] = 1.0 - sum(p[a])
    return p


def multiply(a, b):
    states = range(len(a))
    return [[sum(a[i][k] * b[k][j] for k in states) for j in states] for i in states]


def corrected(proposal):
    p = [[proposal[i][j] * min(1.0, exp(induction(i) - induction(j))) if i != j else 0.0
          for j in STATES] for i in STATES]
    for i in STATES:
        p[i][i] = 1.0 - sum(p[i])
    return p


def boltzmann(exact):
    raw = [ACTIVITY ** s.bit_count() * exp(-surrogate(s) - exact * induction(s)) for s in STATES]
    return [x / sum(raw) for x in raw]


def check(p, pi):
    assert all(min(row) >= -1e-14 and abs(sum(row) - 1.0) < 1e-14 for row in p)
    flux_error = max(abs(pi[i] * p[i][j] - pi[j] * p[j][i]) for i, j in product(range(len(pi)), repeat=2))
    stationary_error = max(abs(sum(pi[i] * p[i][j] for i in range(len(pi))) - pi[j]) for j in range(len(pi)))
    return flux_error, stationary_error


def check_waste_recycling(proposal, pi):
    # Integrate the conditional observable over the uncorrected proposals. Independently
    # summing over equilibrium states gives the target population and full potential energy.
    max_error = 0.0
    for values in ([x.bit_count() for x in STATES], [surrogate(x) + induction(x) for x in STATES]):
        target = sum(pi[x] * values[x] for x in STATES)
        estimate = 0.0
        for x, y in product(STATES, repeat=2):
            alpha = min(1.0, exp(induction(x) - induction(y)))
            estimate += pi[x] * proposal[x][y] * ((1.0 - alpha) * values[x] + alpha * values[y])
        max_error = max(max_error, abs(estimate - target))
    return max_error


def check_mixed_npt():
    # Two distinct rigid species with one orientational bit each and two allowed log-volume values.
    # Component tables differ, so conditioning on a molecular move also changes species probabilities.
    states = range(8)
    reference, residual, exact = [], [], []
    for state in states:
        a, b, large = bool(state & 1), bool(state & 2), bool(state & 4)
        volume = 1.3 if large else 1.0
        u0 = 0.3 * a + 0.4 * b - 0.2 * (a and b) / volume
        eind = -(0.4 * a + 0.1 * b + 0.5 * (a and b)) / volume
        reference.append(volume ** 3 * exp(-1.1 * volume - u0))  # N=2, measure d(ln V)
        residual.append(exp(-eind))
        exact.append(reference[-1] * residual[-1])

    def metropolis(attempts, weights):
        matrix = [[0.0 for _ in states] for _ in states]
        for i in states:
            for mask, prob in attempts:
                j = i ^ mask
                matrix[i][j] = prob * min(1.0, weights[j] / weights[i])
            matrix[i][i] = 1.0 - sum(matrix[i])
        return matrix

    # A has molecular/volume weights 1:1; B has 4:1. Both components are drawn with probability 1/2.
    vol_probability = 0.5 * (1/2 + 1/5)
    a_molecular = (0.5 * 1/2) / (1.0 - vol_probability)
    mol = metropolis([(1, a_molecular), (2, 1.0 - a_molecular)], reference)
    vol = metropolis([(4, 1.0)], exact)
    power = mol
    for m in range(1, 7):
        if m > 1:
            power = multiply(power, mol)
        block = [[power[i][j] * min(1.0, residual[j] / residual[i]) if i != j else 0.0
                  for j in states] for i in states]
        for i in states:
            block[i][i] = 1.0 - sum(block[i])
        qvol = m * vol_probability / (1.0 + (m - 1) * vol_probability)
        assert abs(qvol / (qvol + m * (1.0 - qvol)) - vol_probability) < 1e-14
        mixed = [[qvol * vol[i][j] + (1.0 - qvol) * block[i][j] for j in states] for i in states]
        flux, stat = check(mixed, [w / sum(exact) for w in exact])
        assert max(flux, stat) < 1e-13
    print(f"binary NPT molecular blocks and independent volume moves: flux {flux:.3e}, stationarity {stat:.3e}")


def check_mixture_exchange():
    """Two lattice sites, two activities, indistinguishable molecules within each species."""
    states = list(product(range(3), repeat=2))  # 0 = empty, 1 = A, 2 = B
    activities = {1: 0.35, 2: 1.7}
    size = len(states)
    reference, correction = [], []
    for left, right in states:
        interaction = 0.6 * (left == right != 0) - 0.4 * (left and right and left != right)
        reference.append(activities[1] ** (int(left == 1) + int(right == 1)) *
                         activities[2] ** (int(left == 2) + int(right == 2)) * exp(-interaction))
        correction.append(exp(0.3 * (left == 1) + 0.7 * (right == 2) + 0.9 * (left and right and left != right)))

    # Pick species and exchange direction uniformly. Insertion chooses a site; deletion
    # chooses a molecule of the selected species. Empty, occupied and rejected attempts count.
    inner = [[0.0] * size for _ in states]
    for i, x in enumerate(states):
        for species in activities:
            for site, occupant in enumerate(x):
                if occupant not in (0, species):
                    continue
                trial = list(x)
                inserting = occupant == 0
                trial[site] = species if inserting else 0
                j = states.index(tuple(trial))
                forward = 0.25 / (len(x) if inserting else x.count(species))
                reverse = 0.25 / (trial.count(species) if inserting else len(x))
                inner[i][j] = forward * min(1.0, reference[j] * reverse / (reference[i] * forward))
        inner[i][i] = 1.0 - sum(inner[i])

    exact = [p * r for p, r in zip(reference, correction)]
    pi = [p / sum(exact) for p in exact]
    power = inner
    for m in (1, 2, 3, 4, 5):
        if m > 1:
            power = multiply(power, inner)
        corrected = [[power[i][j] * min(1.0, correction[j] / correction[i]) if i != j else 0.0
                      for j in range(size)] for i in range(size)]
        for i in range(size):
            corrected[i][i] = 1.0 - sum(corrected[i])
        flux, stat = check(corrected, pi)
        assert max(flux, stat) < 1e-13
    print(f"binary GCMC at distinct activities: flux {flux:.3e}, stationarity {stat:.3e}")


if __name__ == "__main__":
    check_mixture_exchange()
    check_mixed_npt()
    q = inner()
    pi0, pi = boltzmann(False), boltzmann(True)
    assert max(check(q, pi0)) < 1e-13
    powers = {1: q}
    for m in range(2, 21):
        powers[m] = multiply(powers[m - 1], q)
    for m in [1, 2, 5, 7, 20]:
        flux, stat = check(corrected(powers[m]), pi)
        print(f"m={m}: max flux residual={flux:.3e}, stationarity residual={stat:.3e}")
        wr_error = check_waste_recycling(powers[m], pi)
        print(f"m={m}: max waste-recycled mean residual={wr_error:.3e}")
        assert max(flux, stat, wr_error) < 1e-13
    frozen_uncorrected = check(powers[20], pi)[0]
    state_dependent_length = check(corrected([powers[1 + i.bit_count()][i] for i in STATES]), pi)[0]
    print(f"without correction: flux residual={frozen_uncorrected:.3e}")
    print(f"m=1+N with endpoint-only correction: flux residual={state_dependent_length:.3e}")
    assert min(frozen_uncorrected, state_dependent_length) > 1e-5
