def recuperar(p, participaciones):
    """Recover s = p(0) from t shares (x, y) via Newton interpolation in Z_p."""
    t = len(participaciones)

    # split shares into x values and y values (everything mod p)
    x = []
    column = []
    for point in participaciones:
        x.append(point[0] % p)
        column.append(point[1] % p)

    # c[k] are the Newton coefficients (divided differences), c[0] = y_0
    c = [column[0]]

    # divided-difference table, column by column
    for k in range(1, t):
        new_column = []
        for i in range(0, t - k):
            numerator = (column[i + 1] - column[i]) % p
            denominator = (x[i + k] - x[i]) % p
            new_column.append(numerator * pow(denominator, -1, p) % p)
        column = new_column
        c.append(column[0])

    # evaluate p(0) from the inside out (Horner scheme)
    result = c[t - 1]
    for k in range(t - 2, -1, -1):
        result = (c[k] + (-x[k]) * result) % p

    return result


if __name__ == "__main__":
    import itertools
    p = 1499
    shares = [(927, 423), (779, 630), (432, 1135), (1069, 696), (740, 269),
              (1445, 1054), (1111, 1101), (464, 467), (44, 546), (938, 1216)]
    ok = all(recuperar(p, list(s)) == 1132 for s in itertools.combinations(shares, 7))
    print("all 120 subsets of 7 shares give 1132:", ok)
    print("with 6 shares:", recuperar(p, shares[:6]))
