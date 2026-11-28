import numpy as np
from scipy.special import gamma


def a(p):
    a = np.sqrt(np.pi) / 2.0
    a *= gamma(p / 4 + 19 / 12)
    a *= gamma(p / 4 - 1 / 12)
    a *= gamma(p / 4 + 5 / 4)
    a /= p + 1
    a /= gamma(p / 4 + 7 / 4)
    return a


if __name__ == "__main__":
    for p in [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]:
        print(f"{p:3.1f} {a(p):5.3f}")
