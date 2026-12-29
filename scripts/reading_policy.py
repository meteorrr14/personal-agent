"""A two-step reading task for comparing tabular SARSA and Q-learning."""
import argparse
from random import Random


def choose(values, epsilon, rng):
    if rng.random() < epsilon:
        return rng.randrange(2)
    return int(values[1] > values[0])  # at a tie prefer submitting / matching by key


def value(first, second, cost, gamma, epsilon=0.0):
    """Exact return with optional uniform exploration at BOTH decisions."""
    p_read = (1 - epsilon) * first + epsilon / 2
    p_wrong = (1 - epsilon) * second + epsilon / 2
    return (1 - p_read) * 0.6 + p_read * (-cost + gamma * (1 - 2 * p_wrong))


def learn(method, *, seed=0, episodes=5000, cost=0.2, gamma=0.9, epsilon=0.2):
    """Estimate action values by averaging observed TD targets per state/action."""
    if method not in ("q", "sarsa"):
        raise ValueError("method must be q or sarsa")
    if not (episodes > 0 and 0 <= cost < float("inf") and 0 <= gamma <= 1 and 0 <= epsilon <= 1):
        raise ValueError("Use positive episodes, finite cost >= 0 and gamma, epsilon in [0, 1]")
    rng = Random(seed)
    start, table = [0.0, 0.0], [0.0, 0.0]
    opened = wrong = 0
    for _ in range(episodes):
        if choose(start, epsilon, rng) == 0:
            start[0] = 0.6  # terminal deterministic payoff
            continue
        opened += 1
        a = choose(table, epsilon, rng)
        # Both methods see the pre-update values. SARSA executes the sampled action.
        continuation = table[a] if method == "sarsa" else max(table)
        target = -cost + gamma * continuation
        start[1] += (target - start[1]) / opened
        wrong += a
        table[a] = (1.0, -1.0)[a]  # terminal deterministic payoff
    first = int(start[1] > start[0])
    second = int(table[1] > table[0])
    return dict(method=method, seed=seed, opened=opened, wrong=wrong,
                q_read=start[1] if opened else None, action=("submit", "read")[first],
                greedy=value(first, second, cost, gamma),
                exploring=value(first, second, cost, gamma, epsilon))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--episodes", type=int, default=5000)
    parser.add_argument("--cost", type=float, default=0.2)
    parser.add_argument("--gamma", type=float, default=0.9)
    parser.add_argument("--epsilon", type=float, default=0.2)
    parser.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    args = vars(parser.parse_args())
    seeds = args.pop("seeds")
    print("method seed opened wrong Q(read) action greedy exploring")
    for seed in seeds:
        for method in ("q", "sarsa"):
            r = learn(method, seed=seed, **args)
            estimate = "NA" if r["q_read"] is None else f"{r['q_read']:.4f}"
            print(method, seed, r["opened"], r["wrong"], estimate, r["action"],
                  f"{r['greedy']:.4f}", f"{r['exploring']:.4f}")


if __name__ == "__main__":
    main()
