"""Finite, exact checks for the accompanying manuscript. Python 3.8+, standard library only."""
import ast
import itertools
from fractions import Fraction as Q
from math import gcd
from pathlib import Path


def check(cond, why):
    if not cond:
        raise ValueError(why)


def rank(a):
    """Integer elimination, with row contents canceled."""
    b = [list(r) for r in a]
    m = len(b)
    if not m:
        return 0
    d = 0
    for j in range(len(b[0])):
        t = next((i for i in range(d, m) if b[i][j]), None)
        if t is None:
            continue
        b[d], b[t] = b[t], b[d]
        x = b[d][j]
        for i in range(d + 1, m):
            y = b[i][j]
            if y:
                v = [x * h - y * k for h, k in zip(b[i], b[d])]
                g = 0
                for h in v:
                    g = gcd(g, h)
                b[i] = [h // g for h in v] if g else v
        d += 1
    return d


def mat(m, n, f):
    return tuple(tuple(int(f(i, j)) for j in range(n)) for i in range(m))


def trans(a):
    return tuple(zip(*a))


def sub(a, x, y):
    return tuple(tuple(a[i][j] for j in y) for i in x)


def signs(a):
    return tuple(tuple(2 * x - 1 for x in row) for row in a)


def indices(mask):
    return tuple(i for i in range(mask.bit_length()) if mask >> i & 1)


def bits(mask):
    return bin(mask).count("1")


def best(a):
    """Enumerate row intersections, merging equal column masks by maximum size."""
    n = len(a[0])
    full = (1 << n) - 1
    win = (0, 0, 0, 0)
    for value in (0, 1):
        table = {full: (0, 0)}
        for i, row in enumerate(a):
            mask = sum(1 << j for j, z in enumerate(row) if z == value)
            for cols, (size, rs) in list(table.items()):
                c = mask & cols
                if c and (c not in table or size + 1 > table[c][0]):
                    table[c] = size + 1, rs | (1 << i)
        for c, (size, rs) in table.items():
            win = max(win, (size * bits(c), rs, c, value))
    area, x, y, value = win
    return area, indices(x), indices(y), value


def cert(a, expected_rank, rectangle):
    check(rank(a) == expected_rank, "rank")
    ar, x, y, z = rectangle
    check(x and y and len(x) == len(set(x)) and len(y) == len(set(y))
          and min(x) >= 0 and max(x) < len(a) and min(y) >= 0 and max(y) < len(a[0])
          and ar == len(x) * len(y), "area")
    check(z in (0, 1) and all(a[i][j] == z for i in x for j in y), "color")
    check(rank(sub(a, x, range(len(a[0])))) + rank(sub(a, range(len(a)), y))
          <= expected_rank + z, "strip")


FACES = tuple(sum(1 << (int(j) - 1) for j in face)
              for face in "134 125 145 234 235 126 136 246 356 456".split())


def kush(x):
    w = bits(x)
    return w - w * (w - 1) // 2 + sum(x & t == t for t in FACES)


def iterate(x, k):
    if not k:
        return x & 1
    b = 6 ** (k - 1)
    return kush(sum(iterate((x >> (i * b)) & ((1 << b) - 1), k - 1) << i
                    for i in range(6)))


def pointer(i, j):
    # Two columns of height two. Alice supplies the marks, Bob supplies
    # one pointer per cell (null, top or bottom in the opposite column).
    p = [(j // (3 ** t)) % 3 for t in range(4)]
    full = [c for c in range(2) if (i >> (2 * c)) & 3 == 3]
    if len(full) != 1:
        return 0
    c = full[0]
    a = [z for z in p[2*c:2*c+2] if z]
    return len(a) == 1 and not (i >> (2 * (1-c) + a[0] - 1) & 1)


def suite():
    yield "identity", mat(12, 12, lambda i, j: i == j)
    yield "IP", mat(16, 16, lambda i, j: bits(i & j) % 2)
    yield "disjoint", mat(16, 16, lambda i, j: not i & j)
    yield "blocks", mat(12, 16, lambda i, j: i // 3 == j // 4)
    for s in (1, 2, 3, 4, 5, 6):
        yield "cyclic%d" % s, mat(12, 12, lambda i, j: (i-j) % 12 < s)
    yield "mixture", mat(16, 16, lambda i, j: i == j if i < 8 else bits(i & j) % 2)
    yield "K-AND", mat(64, 64, lambda i, j: kush(i & j))
    yield "K2-slice", mat(16, 16, lambda i, j: iterate(
        sum(((i + 7*h) & (j + 3*h) & 63) << (6*h) for h in range(6)), 2))
    yield "pointer", mat(16, 81, pointer)
    yield "two-tables", mat(8, 8, lambda i, j:
        ((i >> (j // 4)) ^ (j >> (i // 4))) & 1)


EXPECTED = {
    "identity": (12, 12, 36), "IP": (15, 16, 16), "disjoint": (16, 16, 64),
    "blocks": (4, 4, 48), "cyclic1": (12, 12, 36), "cyclic2": (11, 11, 30),
    "cyclic3": (10, 10, 25), "cyclic4": (9, 9, 20), "cyclic5": (12, 12, 16),
    "cyclic6": (7, 6, 12), "mixture": (16, 16, 64), "K-AND": (31, 32, 64),
    "K2-slice": (15, 16, 56), "pointer": (4, 5, 810), "two-tables": (5, 4, 4)
}


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(a, x):
    return [dot(row, x) for row in a]


def mul(a, b):
    return [mv(trans(b), row) for row in a]


def grid(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    rows = [list(map(Q, row)) + [Q(i == j) for j in range(n)]
            for i, row in enumerate(a)]
    for j in range(n):
        pivot = rows[j][j]
        check(pivot > 0, "positive pivot")
        v = [z / pivot for z in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [x - row[j]*y for x, y in zip(row, v)]
        rows[j] = v
    result = [row[n:] for row in rows]
    check(mul(a, result) == grid(n, lambda i, j: int(i == j)), "inverse")
    return result


def mixed(s, t, u, v, multiplier=2):
    h, l, w = Q(s-t, 2), Q(s-u, 2), Q(s-t-u+v, 4)
    check(h*l + s*w + multiplier*w*w == 2*(h+l)*w, "mixed")


def local(s):
    # Physical factorization s_i vs the jth coordinate vector. Test the
    # first variational step on a short independent list. No roots needed.
    d = len(s[0])
    a = []
    for row in s[1:]:
        v = [(x-y)//2 for x, y in zip(s[0], row)]
        if rank(a+[v]) > len(a):
            a.append(v)
        if len(a) == 6:
            break
    m = len(a)
    if not m:
        return 0
    g, k, rho = Q(2, d), 2, 11
    gram = grid(m, lambda i, j: g*dot(a[i], a[j]))
    hh = grid(m, lambda i, j: k*gram[i][j]**2 + k*k*gram[i][j]**3)
    ca = Q(rho, 1+rho)
    sh = inverse(grid(m, lambda i, j: hh[i][j] + ca*gram[i][j]))
    st = inverse(grid(m, lambda i, j: hh[i][j] + rho*gram[i][j]))

    def inv_f(z):
        w = mv(trans(a), mv(sh, mv(a, z)))
        return [x/(g*(1+rho)) + ca**2*y for x, y in zip(z, w)]

    tr = Q(0)
    for j in range(d):
        e = [int(i == j) for i in range(d)]
        z = inv_f(e)
        tr += z[j]
        coeff = [rho*g*t for t in mv(st, mv(a, z))]
        residual = [x-y for x, y in zip(z, mv(trans(a), coeff))]
        check([g*(x+rho*y) for x, y in zip(z, residual)] == e, "normal equation")
        value = g*dot(z, z)+dot(coeff, mv(hh, coeff))+rho*g*dot(residual, residual)
        check(value == z[j] and 0 < value <= 1/g, "minimum")
        check(all(s[0][j]*r[j] in (0, 1) for r in a), "binary differences")
    check(0 < tr/d <= 1/g, "inverse trace")
    for i, z in enumerate(a):
        value = (1+rho)*g*dot(z, z)-(rho*g)**2*dot(mv(a, z), mv(st, mv(a, z)))
        check(g*dot(z, z) <= value <= gram[i][i]+hh[i][i], "one term")
    return d


def spectrum(a, r, ds):
    s = signs(a)
    m, n = len(a), len(a[0])
    size = m*n
    check(all(t**h == t for row in a for t in row for h in (1, 2, 5)), "binary")
    e = sum(map(sum, a))
    check(sum(x*x for row in s for x in row) == size, "energy")
    for b, d, t in [(s, ds, size), (a, r, e)]:
        g = mul(b, trans(b))
        tr2 = sum(x*x for row in g for x in row)
        check(d*tr2 >= t*t, "fourth moment")
        if d*tr2 == t*t and d:
            check([[x*d for x in row] for row in mul(g, b)] ==
                  [[x*t for x in row] for row in b], "flat equality")
    # ||S||_* <= 1+2 sqrt(r p) after normalization. Check the lower
    # bound ||S||_*^2 >= 1/tr((SS^T)^2) against it without square roots.
    q = Q(sum(dot(x, y)**2 for x in s for y in s), size**2)
    u = Q(r*min(e, size-e), size)
    c = 1/q-1-4*u
    check(c <= 0 or c*c <= 16*u, "norm sandwich")
    return local(s)+local(trans(s))


def strip_test(a):
    # A phase on the original labels, including duplicates, using first times.
    m, n = len(a), len(a[0])
    rx, cy = [None]*m, [None]*n
    x, y = list(range(m)), list(range(n))
    start = rank(a)
    if start < 2:
        return 0
    cases = []
    while x and y:
        b = sub(a, x, y)
        if 4*rank(b) <= 3*start:
            break
        ar, u, v, color = best(b)
        cert(b, rank(b), (ar, u, v, color))
        ax, by = [x[i] for i in u], [y[j] for j in v]
        if rank(sub(a, ax, y)) <= rank(sub(a, x, by)):
            for i in ax:
                rx[i] = len(cases)
            cases.append((ax, y))
            x = [i for i in x if rx[i] is None]
        else:
            for j in by:
                cy[j] = len(cases)
            cases.append((x, by))
            y = [j for j in y if cy[j] is None]
        check(len(x)*len(y) <= len(b)*len(b[0])-ar, "decrease")
    end = len(cases)
    cases.append((x, y))
    check(all(4*rank(sub(a, u, v)) <= 3*start for u, v in cases), "phase rank")
    for i, j in itertools.product(range(m), range(n)):
        time = min(end if rx[i] is None else rx[i], end if cy[j] is None else cy[j])
        check(i in cases[time][0] and j in cases[time][1], "time")
    return end


def families():
    check(set(map(kush, range(64))) == {0, 1}, "polynomial")
    for k in (1, 2, 3):
        check(iterate(0, k) == 0 and all(iterate(1 << i, k) == 1
                                       for i in range(6**k)), "sensitivity")
    total = 0
    for name, a in suite():
        r, d, area = EXPECTED[name]
        rect = best(a) if len(a) <= 16 else (64, tuple(range(8)), tuple(range(0, 64, 8)), 0)
        cert(a, r, rect)
        check(rect[0] == area and rank(signs(a)) == d, "family")
        total += spectrum(a, r, d)
        if len(a) <= 16:
            strip_test(a)
        else:
            strip_test(sub(a, range(12), range(12)))
    print("families", len(EXPECTED), "variational systems", total)
    print("K-AND ranks 31/32 | pointer ranks 4/5 | IP ranks 15/16")


def tiny():
    for t in itertools.product((-1, 1), repeat=4):
        mixed(*t)
    phases = count = 0
    for mask in range(512):
        a = mat(3, 3, lambda i, j: (mask >> (3*i+j)) & 1)
        r = rank(a)
        rec = best(a)
        cert(a, r, rec)
        areas = []
        for i, j in itertools.product(range(1, 8), repeat=2):
            z = sub(a, indices(i), indices(j))
            if len(set(itertools.chain.from_iterable(z))) == 1:
                areas.append(bits(i)*bits(j))
        check(rec[0] == max(areas), "optimum")
        d = rank(signs(a))
        check(abs(r-d) <= 1, "sign rank change")
        deletions = strip_test(a)
        check((deletions > 0) == (r >= 2), "phase eligibility")
        phases += int(deletions > 0)
        count += deletions
    check((phases, count) == (462, 516), "deletion totals")
    print("sign corners 16 | Boolean 3x3 matrices 512 | deletions", count)


def cover(a):
    # A half-integral cover from row stars and column stars, followed
    # by rounding and the two-player halving protocol.
    m, n = len(a), len(a[0])
    whole = (1 << (m*n))-1
    first = collections_for(a)
    second = [(z, y, x) for z, x, y in collections_for(trans(a))]
    rects = first+second
    masks = [sum(1 << (i*n+j) for i in x for j in y) for z, x, y in rects]
    for t in range(m*n):
        check(sum(b >> t & 1 for b in masks) == 2, "fractional cover")
    rem = whole
    chosen = []
    while rem:
        idx = max(range(len(rects)), key=lambda u: bits(masks[u] & rem))
        check(bits(masks[idx] & rem)*len(rects) >= 2*bits(rem), "greedy")
        chosen.append(rects[idx])
        rem &= ~masks[idx]
    rounded(a, chosen)
    return len(chosen)


def collections_for(a):
    return [(z, (i,), tuple(j for j, v in enumerate(row) if v == z))
            for i, row in enumerate(a) for z in set(row)]


def rounded(a, rectangles):
    for i, j in itertools.product(range(len(a)), range(len(a[0]))):
        zeros = [(x, y) for z, x, y in rectangles if z == 0]
        ones = [(x, y) for z, x, y in rectangles if z == 1]
        steps = 0
        while zeros:
            old = len(zeros)
            for x, y in ones:
                if i in x and 2*sum(not set(x).isdisjoint(u) for u, v in zeros) <= old:
                    zeros = [(u, v) for u, v in zeros if not set(x).isdisjoint(u)]
                    break
            else:
                for x, y in ones:
                    if j in y and 2*sum(not set(y).isdisjoint(v) for u, v in zeros) <= old:
                        zeros = [(u, v) for u, v in zeros if not set(y).isdisjoint(v)]
                        break
                else:
                    break
            check(2*len(zeros) <= old, "halving")
            steps += 1
        check(int(not zeros) == a[i][j], "cover simulation")
        check(steps <= len(rectangles).bit_length(), "cover depth")


def shatter(d):
    a = mat(1 << d, d, lambda i, j: i >> j & 1)
    # For each nonempty set of columns, count the rows of either color.
    top = 0
    for mask in range(1, 1 << d):
        for z in (0, 1):
            hits = sum(all(row[j] == z for j in indices(mask)) for row in a)
            check(hits == 1 << (d-bits(mask)), "index count")
            top = max(top, hits*bits(mask))
    check(top == 1 << (d-1), "shatter bound")


def cover_tests():
    for d in range(1, 9):
        shatter(d)
    count = 0
    for mask in range(512):
        a = mat(3, 3, lambda i, j: (mask >> (3*i+j)) & 1)
        count += cover(a)
    for name, a in suite():
        count += cover(sub(a, range(min(12, len(a))), range(min(12, len(a[0])))))
    print("Index dimensions 1..8 | fractional covers 527 | rounded rectangles", count)


def walsh(seq):
    y = list(seq)
    h = 1
    while h < len(seq):
        for i in range(0, len(y), 2*h):
            for j in range(i, i+h):
                y[j], y[j+h] = y[j]+y[j+h], y[j]-y[j+h]
        h *= 2
    return y


def xor_checks():
    groups = {}
    for m in range(256):
        f = [1-2*((m >> t) & 1) for t in range(8)]
        a = walsh(f)
        check(walsh(a) == [8*z for z in f] and dot(a, a) == 64, "Walsh")
        s = sum(bool(x) for x in a)
        h = Q(sum(abs(x) for x in a), 8)
        b = mat(8, 8, lambda i, j: f[i ^ j])
        check(rank(b) == s and h*h <= s, "XOR")
        for t in range(8):
            check(sum(a[i]*a[i ^ t] for i in range(8)) == 64*(t == 0), "convolution")
        groups[s] = groups.get(s, 0)+1
    for t in (2, 4, 8):
        for h in (2, 4, 8, 16):
            n = h*h
            f = [1-2*(bits((i % h) & (i//h)) % 2) for i in range(n)]
            a = walsh(f+[1]*((t-1)*n))
            check(a[0] == (t-1)*n+h, "selector mean")
            check(all(abs(a[j]) == (n-h if j % n == 0 else h)
                      for j in range(1, t*n)), "selector spectrum")
            check(sum(x*x for j, x in enumerate(a) if j % n) == t*(n-1)*n,
                  "selector mass")
    for q in (2, 3, 4):
        n = q*(1 << q)
        a = mat(n, n, lambda i, j: ((i >> (j >> q)) ^ (j >> (i >> q))) & 1)
        s = signs(a)
        check(rank(a) == 1+q*q and rank(s) == q*q, "table ranks")
        check(len(set(s)) == len(set(trans(s))) == n, "table labels")
        u = mat(n, q*q, lambda i, j: int((i >> q) == j//q)*(1-2*((i >> (j % q)) & 1)))
        v = mat(n, q*q, lambda i, j: int((i >> q) == j % q)*(2*((i >> (j//q)) & 1)-1))
        check(mul(u, trans(v)) == list(map(list, s)), "address product")
        for x in (u, v):
            check(mul(trans(x), x) == grid(q*q, lambda i, j: (1 << q)*(i == j)),
                  "address orthogonality")
    print("XOR functions", sum(groups.values()), "| selectors 12 | table sizes 2, 3, 4")


def kernel_checks():
    # R is a rational positive square root of K, with K diagonal 1/4.
    # Equal off-diagonal normalized entries are Gaussian on a simplex.
    couplings = set()
    pairs = 0
    for z in (Q(1, 12), Q(1, 7), Q(1, 5)):
        a = (1-3*z*z)/(2*(1+3*z*z))
        b = z/(1+3*z*z)
        check(a > b > 0, "positive root")
        r = grid(4, lambda i, j: a if i == j else b)
        k = mul(r, r)
        gamma = grid(4, lambda i, j: r[i][j]**2)
        couplings.add(tuple(map(tuple, gamma)))
        check(all(sum(v) == Q(1, 4) for v in gamma+trans_as_lists(gamma)), "coupling")
        check(all(k[i][i] == Q(1, 4) and 0 < k[i][(i+1) % 4] < Q(1, 4)
                  for i in range(4)), "kernel")
        for mask in range(1, 16):
            f = [int((mask >> i) & 1) for i in range(4)]
            h = grid(4, lambda i, j: -k[i][j]*f[j]*(f[i]-f[j])**2)
            corrected = grid(4, lambda i, j: k[i][j]*f[j]+h[i][j])
            check(corrected == trans_as_lists(corrected), "symmetric matrix")
            e = mul(inverse(r), h)
            loss = sum(gamma[i][j]*(f[i]-f[j])**2 for i in range(4) for j in range(4))
            check(loss <= 2*sum(dot(row, row) for row in e), "coupling error")
            pairs += 1
    check((len(couplings), pairs) == (3, 45), "coupling totals")
    print("rational square-root couplings", len(couplings), "| coupling-test pairs", pairs)


def trans_as_lists(a):
    return [list(row) for row in trans(a)]


def numerics():
    # Integrated curvature on [max(a,b,eta),2 max(a,b,eta)] and
    # rational contractions for the two normalizations.
    for a, b in itertools.product((Q(0), Q(1, 128), Q(1, 3), Q(3), Q(10)), repeat=2):
        eta = Q(1, 64)
        m = max(a, b, eta)
        check(m/((a+2*m)*(b+2*m)) >= 1/(9*(a+b+2*eta)), "curvature")
    for d in (1, 2, 5, 16, 32, 81):
        for g in (Q(1), Q(3, 2), Q(4), Q(16)):
            if g*g > 16*d:
                continue
            # Square the trace-budget inequalities, eliminating sqrt(d).
            k, c = 37, 10**8
            t2 = g*g*d*c*c/(k*k)
            check(g**4/(k*k*t2) <= Q(16, c*c), "quadratic pair")
            check(g*g*d/(k*k*t2) == Q(1, c*c), "mixed fluctuation")
    for s, t, p in itertools.product((Q(0), Q(1), Q(-2), Q(3, 7)), (0, 1),
                                     (Q(-2), Q(1, 9), Q(1))):
        check(3*s*t-s*s*t-s*t*t+p*(s-t)**2 == t+(p-t)*(s-t)**2, "symmetric")
    for a, b, u, v, z in itertools.product(range(1, 5), range(1, 4), range(-2, 3),
                                            range(-2, 3), range(-2, 3)):
        a += b
        check(b*(z-v)**2+(a-b)*(z-Q(a*u-b*v, a-b))**2 ==
              a*(z-u)**2+Q(a*b, a-b)*(u-v)**2, "change of center")
    for a, b in itertools.product(range(1, 5), repeat=2):
        for s, t in itertools.product(range(-2, 3), repeat=2):
            check((b*s-a*t)**2 <= (a+b)**2*(s*s+t*t), "commutator")
    # Powers of rational Bernstein bases for the majority estimate.
    for j in range(1, 12):
        steps = 2*j+1
        bad = sum(2**(steps-bits(i)) for i in range(1 << steps)
                  if 2*bits(i) >= steps) if j <= 5 else sum(
                      choose(steps, z)*2**(steps-z) for z in range(j+1, steps+1))
        check(bad*bad <= 8**steps, "majority")
    print("curvature, mixed constants, interpolation, majority OK")


def choose(n, k):
    x = 1
    for i in range(k):
        x = x*(n-i)//(i+1)
    return x


def accounting():
    # Check the summations by bands and the aggregate overlap constants.
    w, ratio = Q(3, 4), Q(1, 16)
    tail = w**(-3)/(1-ratio**2/w)
    check(tail+Q(1, 100) < 3, "tail sum")
    loss = Q(1, 100)
    check(w**(-2)-1+loss+2*ratio**2 < Q(9, 10)**2, "reflection")
    check(3*ratio**2 < Q(11, 100)**2, "off diagonal")
    check(1-loss-Q(101, 200) > Q(2, 3)**2, "kept")
    check((Q(2, 3)-ratio)**2 > Q(1, 4), "overlap")
    for n in (2, 3, 5, 8, 16, 63, 81, 128, 511, 1024, 2**40):
        m = 32*(2*n-1).bit_length()
        check(ratio**m >= Q(1, (2*n)**256), "terminal threshold")
        check(8*n*w**m*64*n < Q(1, 1000), "grid end")
    for b in range(1, 18):
        # Singular value in [16^-b,16^(1-b)). Each j<b pays at most
        # 256^{1+j-b}. Each j>=b pays at most (1+j-b)*log(512).
        left = sum(w**j*Q(256)**(1+j-b) for j in range(b))
        right = sum(w**j*(1+j-b) for j in range(b, 3*b+25))
        check(left <= w**b/(w-Q(1, 256)) and right <= w**b/(1-w)**2, "log sum")
    for ell in range(1, 5):
        trees = {(1, 0): 1}
        # (leaves, branching vertices), plane trees with arities 2,3
        for step in range(ell):
            new = {(1, 0): 1}
            pairs = {}
            for (a, b), u in trees.items():
                for (c, d), v in trees.items():
                    key = (a+c, b+d+1)
                    pairs[key] = pairs.get(key, 0)+u*v
            new.update(pairs)
            for (a, b), u in pairs.items():
                for (c, d), v in trees.items():
                    key = (a+c, b+d)
                    new[key] = new.get(key, 0)+u*v
            trees = new
        for a, b in trees:
            check(1+b <= a <= 1+2*b, "branchings")
            check(sum(v for (i, j), v in trees.items() if i == a) <= 16**a, "trees")
    # Exponents in k L^5 and g sqrt(n) k^-2 L^3.
    lg = Q(-2, 3)
    check(lg+5 == 3-2*lg == Q(13, 3), "logarithm balance")
    for beta in (Q(0), Q(1, 4), Q(5, 14), Q(3, 8), Q(1, 2)):
        a = (beta+Q(1, 2))/3
        check(a == beta+Q(1, 2)-2*a, "power balance")
        check((a < Q(1, 3)) == (beta < Q(1, 2)), "threshold")
        check((a < min(beta, Q(1, 3))) == (Q(1, 4) < beta < Q(1, 2)), "benchmark range")
    check((Q(5, 14)+Q(1, 2))/3 == Q(2, 7), "two sevenths")
    check((Q(3, 8)+Q(1, 2))/3 == Q(7, 24), "sparse")
    print("aggregate grid and trees OK | powers 1/3, 7/24, 2/7, 1/4 | log 13/3")


def syntax():
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    nodes = list(ast.walk(tree))
    counts = (sum(isinstance(x, ast.Assert) for x in nodes),
              sum(isinstance(x, ast.Call) and isinstance(x.func, ast.Name) and
                  x.func.id in ("eval", "exec") for x in nodes),
              sum((isinstance(x, ast.Constant) and isinstance(x.value, (float, complex)))
                  or (isinstance(x, ast.Call) and isinstance(x.func, ast.Name)
                      and x.func.id in ("float", "complex")) for x in nodes),
              sum(isinstance(x, ast.ExceptHandler) and not any(
                  isinstance(y, ast.Raise) for y in ast.walk(x)) for x in nodes))
    check(counts == (0, 0, 0, 0), "AST")
    print("AST", "/".join(map(str, counts)))


def negatives():
    s = dict(suite())
    a = s["identity"]
    calls = [
        ("rank", lambda: cert(a, 11, best(a))),
        ("area", lambda: cert(a, 12, (2, (0, 0), (0,), 1))),
        ("color", lambda: cert(a, 12, (2, (0,), (0, 1), 1))),
        ("cover simulation", lambda: rounded(((0, 1),), [(0, (0,), (0,))])),
        ("Walsh support", lambda: check(sum(x != 0 for x in walsh([1, 1, 1, -1])) < 4, "Walsh support")),
        ("mixed", lambda: mixed(1, 1, 1, -1, 1)),
        ("Kushilevitz", lambda: check(rank(s["K-AND"]) == 3, "Kushilevitz")),
        ("pointer", lambda: check(rank(s["pointer"]) == 16, "pointer")),
        ("IP", lambda: check(rank(s["IP"]) == 16, "IP")),
        ("zero block", lambda: check(best(a)[0] > 36, "zero block")),
        ("sampling", lambda: check(rank(sub(a, range(2, 12), range(12))) <= 6, "sampling")),
        ("flatness", lambda: check(len(set(signs(s["two-tables"]))) <= 4, "flatness")),
        ("density", lambda: check(best(s["cyclic6"])[0] >= 144//4, "density")),
        ("power", lambda: check((Q(1, 2)+Q(1, 2))/3 < Q(1, 3), "power")),
        ("overlap", lambda: check((Q(2, 3)-Q(1, 2))**2 > Q(1, 4), "overlap")),
    ]
    rejected = 0
    for why, action in calls:
        try:
            action()
        except ValueError as exc:
            if exc.args != (why,):
                raise
            rejected += 1
        else:
            raise ValueError("false claim accepted: "+why)
    check(rejected == len(calls), "controls")
    print("rejected", rejected)


if __name__ == "__main__":
    syntax()
    families()
    tiny()
    cover_tests()
    xor_checks()
    kernel_checks()
    numerics()
    accounting()
    negatives()
    print("PASS")
