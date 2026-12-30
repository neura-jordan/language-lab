"""Independent finite checks for the 178-bit Collatz filter. Run with python3 -B."""
from collections import Counter

H, N = 178, 227
S, Q = 135, 90                    # (110)^45
WIDTH = 154 - S
STEP = 3 ** Q


def coefficient_bound():
    # For fixed j the bound increases with the odd input count a.
    a = 0
    bounds = []
    for j in range(1, N + 1):
        while 3 ** (a + 1) < 1 << j:
            a += 1
        p = 3 ** a
        bounds.append((a * p // (3 * ((1 << j) - p)), j, a))
    cap, j, a = max(bounds)
    assert (cap, j, a) == (3326, 149, 94)
    for x in range(2, cap + 1):
        p, y = 1, x
        for i in range(1, N + 1):
            if y & 1:
                p *= 3
                y = 3 * y + 1
            y //= 2
            assert (p < 1 << i) == (y < x), (x, i, p, y)
            if y < x:
                break
    print("Maximum integer cap, step, odd inputs:", (cap, j, a))
    print("Small starts tested without stopping at marks:", cap - 1)


def direct(x, y, start):
    for j in range(start, N + 1):
        if y < x:
            return j, "tie" if y % 8 == 7 else "descent"
        if y % 8 == 7:
            return j, "mark"
        y = (3 * y + 1) // 2 if y % 2 else y // 2
    raise AssertionError(("no event", x))


def by_states():
    # x+5=t*2^135. T^3(x)+5=9(x+5)/8 along the initial blocks.
    accepted = {}
    for t in range(1, (1 << WIDTH) + 1):
        x = (t << S) - 5
        event = direct(x, t * STEP - 5, S)
        j, kind = event
        if j > H or (j >= H - 2 and kind == "mark"):
            accepted[t] = event
        if j >= H - 2:
            assert direct(x, x, 0) == event, t
    return accepted


def by_parities():
    accepted = {}
    mutations = Counter()

    def visit(i, t, y, power, run):
        # t is fixed modulo 2^i. Raising it by 2^i raises y by power.
        if i < WIDTH:
            for b in (0, 1):
                z = y + b * power
                odd = z & 1
                r = run + 1 if odd else 0
                p = power * (3 if odd else 1)
                if r == 3 or p < 1 << (S + i + 1):
                    continue
                visit(i + 1, t + (b << i), (z * (3 if odd else 1) + odd) // 2, p, r)
            return
        if t == 0:           # the positive representative is 2^WIDTH
            t, y = 1 << WIDTH, y + power
        drop, mark, late = N + 1, N + 1, N + 1
        # Bits through index N+2 are needed to decide a mark at N.
        for j in range(S + WIDTH, N + 3):
            odd = y & 1
            run = run + 1 if odd else 0
            if run >= 3:
                if j - 2 < H - 2:
                    return
                mark = min(mark, j - 2)
                if j - 2 >= H:
                    late = min(late, j - 2)
            if odd:
                power *= 3
                y = 3 * y + 1
            y //= 2
            if power < 1 << (j + 1):
                if j + 1 <= H:
                    return
                drop = min(drop, j + 1)
        assert t not in accepted
        assert min(drop, mark) <= N, t
        kind = "tie" if drop == mark else "descent" if drop < mark else "mark"
        accepted[t] = min(drop, mark), kind
        if min(drop, late) != min(drop, mark):
            mutations["skip marks at 176 and 177"] += 1
        if drop == mark:
            mutations["prioritize a mark over a simultaneous descent"] += 1

    visit(0, 0, -5, STEP, 0)
    return accepted, mutations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active.")
    coefficient_bound()
    expected = by_states()
    actual, errors = by_parities()
    assert expected == actual
    print("Family size and retained starts:", 1 << WIDTH, len(expected))
    for event, count in sorted(Counter(expected.values()).items()):
        print(event, count, "minimum t", min(t for t, v in expected.items() if v == event))
    print("Disagreements under deliberate perturbations:", dict(errors))
    assert tuple(sorted(errors.values())) == (2, 12)
    witness = 18036704979179144096564266446334569840667262971
    assert direct(witness, witness, 0) == (227, "descent")
    print("Witness first event: 227, descent")
