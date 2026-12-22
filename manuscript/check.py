"""Exact finite computations for the modulus-eight indicator series. Python 3.8+."""
P = 101
keep = [*range(17), 18, 20, 22, 23]
delay = {17: 6, 19: 14, 21: 10}
reps = [(1, i) for i in range(8)] + [(2, 1), (2, 3), (4, 1)]


def block(u, v):
    if u % 8 == 0:
        return 11
    return next(i for i, (r, s) in enumerate(reps)
                if any((u - k*r) % 8 == (v - k*s) % 8 == 0 for k in (1, 3, 5, 7)))


def place(b, u, v):
    row = [0]*24
    if b == 11:
        row[23] = u
    else:
        row[2*b+1:2*b+3] = [u, v]
    return row


def digit(j, bit):
    if j == 0:
        return place(1, 1, 1) if bit else [1]+[0]*23
    if j == 23:
        return place(11, 1+bit, 0)
    r, s = reps[(j-1)//2]
    u, v = j % 2, 1-j % 2
    if bit:
        return place(block(r+s, s), u+v, v)
    return place(block(r, r+s), u, u+v)


def reduce_row(row, t):
    a = row[:]
    for i, j in delay.items():
        a[j] += t*a[i]
    return [a[j] % P for j in keep]


def transition(t):
    columns = [[u+t*v for u, v in zip(digit(j, 0), digit(j, 1))] for j in range(24)]
    rows = list(zip(*columns))
    return [reduce_row(list(rows[i]), t*t) for i in keep]


def det(M):
    a = [row[:] for row in M]
    d = 1
    for j in range(len(a)):
        k = next((i for i in range(j, len(a)) if a[i][j] % P), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            d = -d
        d = d*a[j][j] % P
        for i in range(j+1, len(a)):
            m = a[i][j]*pow(a[j][j], -1, P)
            a[i] = [(x-m*y) % P for x, y in zip(a[i], a[j])]
    return d


a = [0, 1]
for n in range(1, 51):
    a.append(a[n])
    a.append(a[n]+a[n+int(a[n] % 8 != 0)])
raw = [[1]+[0]*23] + [place(block(u, v), u, v) for u, v in zip(a[1:], a[2:])]
assert len(raw) == 101
for n in range(101):
    columns = [digit(j, n % 2) for j in range(24)]
    assert raw[n] == [sum(x*y for x, y in zip(row, raw[n//2])) for row in zip(*columns)]
    for i, j in delay.items():
        assert raw[n][i] == (raw[n-1][j] if n else 0)
indices = [0,20,26,1,40,11,2,7,22,14,17,16,19,5,23,13,10,12,24,15,21,52,27,43,41,
           47,66,48,32,38,30,36,35,44,39,33,8,50,4,34,28,46,53,55,56,3,42,67,49,54,
           9,31,37,18,51,58,25,57,45,62,59,29,63,6,80,86,87,88,68,89,76,100,77,92,82,
           70,65,94,64,74,81,69,60,90]
M = [[raw[n-j][i] if n >= j else 0 for j in range(4) for i in keep] for n in indices]
assert len(M) == len(M[0]) == 84
O = []
t = 2
for s in range(22):
    N = transition(t)
    O.append(reduce_row([0, 1]*12, t))
    if s == 20:
        obs, last, arg = det(O), det(N), t
        # Row zero of the adjugate, evaluated at x = 2.
        q = [(-1)**i * det([r[1:] for r in O[:i]+O[i+1:]]) % P for i in range(21)]
        assert q[-1] != 0
        assert [sum(x*y for x, y in zip(q, c)) % P for c in zip(*O)] == [obs]+[0]*20
    if s == 21:
        break
    O = [[sum(x*y for x, y in zip(r, c)) % P for c in zip(*N)] for r in O]
    t = t*t % P
p = [(-1)**i*det(O[:i]+O[i+1:]) % P for i in range(22)]
assert all(sum(x*y for x, y in zip(p, c)) % P == 0 for c in zip(*O))
values = det(M), det(transition(0)), obs, arg, last, p[-1]
assert values == (61, 100, 17, 81, 98, 51)
print("Modulo 101, det M, det N(0), det O20(2), 2^(2^20), det N(81), p21(2) =", values)
print("Modulo 101, q20(2), b(2) =", (q[-1], obs))
