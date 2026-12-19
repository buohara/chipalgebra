"""A background with central flux in three planes: turns S, C, S C on directions 1, 2, 3 (vertex block only).

The fluxes on the faces 12, 13 and 23 are all cube roots of unity times 1. The vertex equation has complex
coefficients at first. After the step factor X3 is multiplied by a cube root of unity it is real:

    s^3 - 9 s  =  sum_i (X_i^3 + 1/X_i^3)  -  3 (X1 X2 / X3 + X3 / (X1 X2)),        s = M - u4.

So this background gives no equation with complex coefficients. It is a candidate for a next row (FINDINGS.md,
section 4); nothing is counted here.

Run from the repository root:  python3 mining/strong-su3/third_turn.py        (under a second)
"""
import sympy as sp

w = sp.symbols("w")


def red(e):
    """reduce modulo w^2 + w + 1"""
    return sp.rem(sp.expand(e), w ** 2 + w + 1, w)


def dagger(U):
    return U.T.applyfunc(lambda e: red(e.subs(w, -1 - w)))


def main():
    S = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    C = sp.diag(1, w, -1 - w)
    SC = (S * C).applyfunc(red)
    X1, X2, X3, Y1, Y2, Y3, s = sp.symbols("X1 X2 X3 Y1 Y2 Y3 s")          # Y_i stands for 1 / X_i
    K = s * sp.eye(3) - X1 * S - Y1 * dagger(S) - X2 * C - Y2 * dagger(C) - X3 * SC - Y3 * dagger(SC)
    inverse = {X1 * Y1: 1, X2 * Y2: 1, X3 * Y3: 1}

    def tidy(e):
        e = sp.expand(e)
        for _ in range(3):
            e = sp.expand(e.subs(inverse))
        return sp.expand(red(e))

    d = tidy(K.det())
    show = {Y1: 1 / X1, Y2: 1 / X2, Y3: 1 / X3}
    print("turns S, C, S C; vertex equation:")
    print("  ", sp.collect(d.subs(show), s), "= 0")
    print("   complex coefficients:", d.has(w))
    target = s ** 3 - 9 * s - (X1 ** 3 + Y1 ** 3 + X2 ** 3 + Y2 ** 3 + X3 ** 3 + Y3 ** 3) + 3 * (X1 * X2 * Y3 + X3 * Y1 * Y2)
    for name, c, cbar in (("1", 1, 1), ("w", w, -1 - w), ("w^2", -1 - w, w)):
        e = tidy(d.subs({X3: c * X3, Y3: cbar * Y3}, simultaneous=True))
        print(f"   X3 -> {name} X3: complex coefficients: {e.has(w)}"
              + ("" if e.has(w) else f"; equals s^3 - 9 s - sum_i (X_i^3 + 1/X_i^3) + 3 (X1 X2 / X3 + X3 / (X1 X2)): {sp.expand(e - target) == 0}"))


if __name__ == "__main__":
    main()
