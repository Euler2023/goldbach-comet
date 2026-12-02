"""Rational bounds for the limiting probability in the P=6 example."""
from fractions import Fraction
from itertools import product
from math import isqrt, prod


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def ceil_ratio(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def main():
    exponent = 96
    cutoff = 401
    prime_list = [q for q in range(5, cutoff + 1) if is_prime(q)]
    head = prime_list[:9]
    moment = Fraction(1)
    for q in prime_list[9:]:
        a = Fraction(q - 1, q - 2)
        moment *= 1 + (a**exponent + a**(-exponent) - 2) / q

    # cosh(z) <= 1/(1-z^2/2) and exp(t) <= 1/(1-t), in the ranges below.
    z = Fraction(exponent, cutoff - 2)
    log_tail_bound = (z*z / 2) / (1 - z*z / 2)
    assert log_tail_bound < 1 and moment / (1 - log_tail_bound) < 4

    scale = 10**10
    lower_units = upper_units = 0
    for signs in product((-1, 0, 1), repeat=len(head)):
        # ratio = exp(head contribution) / 2, kept as an integer pair.
        numerator, denominator, multiplicity = 1, 2, 1
        for q, sign in zip(head, signs):
            if sign == 1:
                numerator *= q - 1
                denominator *= q - 2
            elif sign == -1:
                numerator *= q - 2
                denominator *= q - 1
            else:
                multiplicity *= q - 2
        small, large = sorted((numerator, denominator))
        error_units = min(scale // 2, ceil_ratio(4 * scale * small**exponent,
                                                 large**exponent))
        if numerator > denominator:
            lower_units += multiplicity * (scale - error_units)
            upper_units += multiplicity * scale
        elif numerator < denominator:
            upper_units += multiplicity * error_units
        else:
            lower_units += multiplicity * (scale // 2)
            upper_units += multiplicity * (scale // 2)

    total = scale * prod(head)
    lower = Fraction(lower_units, total)
    upper = Fraction(upper_units, total)
    assert lower > Fraction(1, 40000) and upper < Fraction(9, 100000)
    print(f"{lower} <= density <= {upper}")


if __name__ == "__main__":
    main()
